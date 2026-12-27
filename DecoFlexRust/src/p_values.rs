//! The tests for the markers of Seurat, other than Wilcoxon.
//!
//! The regressions repeat the iterations of `glm` and `MASS::glm.nb`, because the
//! p-values of the genes that are only in one of the sides depend on where they
//! stop.

use std::f64::consts::PI;

use rand_mt::Mt;
use special::{Beta, Error as _, Gamma};

use crate::markers::tail;
use crate::{error, Error, Result};

/// Test for the markers, with its name in Seurat.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Test {
    /// `wilcox`
    #[default]
    Wilcoxon,
    /// `t`
    WelchT,
    /// `bimod`, likelihood ratio for values with many zeros.
    Bimod,
    /// `negbinom`, regression of the counts.
    NegativeBinomial,
    /// `poisson`, regression of the counts.
    Poisson,
    /// `LR`, regression of the group.
    LogisticRegression,
}

impl std::str::FromStr for Test {
    type Err = Error;

    fn from_str(name: &str) -> Result<Self> {
        Ok(match name {
            "wilcox" => Self::Wilcoxon,
            "t" => Self::WelchT,
            "bimod" => Self::Bimod,
            "negbinom" => Self::NegativeBinomial,
            "poisson" => Self::Poisson,
            "LR" => Self::LogisticRegression,
            _ => return error(format!("the test {name:?} does not exist")),
        })
    }
}

// Limits of glm in R.
const GLM_EPSILON: f64 = 1e-8;
const GLM_ITERATIONS: usize = 25;

/// The distinct values of a gene, and the number of cells of a group and of the rest
/// with each of them.
pub(crate) struct GeneValues {
    value: Vec<f64>,
    cells: [Vec<f64>; 2],
    size: [f64; 2],
}

impl GeneValues {
    /// The zeros are not in `values`.
    pub(crate) fn new(values: &mut [(f64, usize)], group: usize, size: f64, rest: f64) -> Self {
        values.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let mut counts: Vec<(f64, [f64; 2])> = Vec::new();
        let mut zeros = [size, rest];
        for same in values.chunk_by(|a, b| a.0 == b.0) {
            let inside = same.iter().filter(|v| v.1 == group).count() as f64;
            let count = [inside, same.len() as f64 - inside];
            zeros = [zeros[0] - count[0], zeros[1] - count[1]];
            counts.push((same[0].0, count));
        }
        if zeros[0] + zeros[1] > 0.0 {
            let at = counts.partition_point(|c| c.0 < 0.0);
            counts.insert(at, (0.0, zeros));
        }
        Self {
            value: counts.iter().map(|c| c.0).collect(),
            cells: [0, 1].map(|side| counts.iter().map(|c| c.1[side]).collect()),
            size: [size, rest],
        }
    }

    /// NaN if it can not be calculated, and nothing if Seurat leaves the gene out.
    pub(crate) fn p_value(&self, test: Test) -> Option<f64> {
        match test {
            Test::WelchT => Some(self.welch()),
            Test::Bimod => Some(self.bimod()),
            Test::NegativeBinomial => self.negative_binomial(),
            Test::Poisson => self.can_be_fitted().then(|| self.fit(None, None).1),
            Test::LogisticRegression => Some(self.logistic()),
            Test::Wilcoxon => unreachable!("it uses the ranks"),
        }
    }

    fn welch(&self) -> f64 {
        welch(
            moments(&self.value, &self.cells[0]),
            moments(&self.value, &self.cells[1]),
        )
    }

    fn bimod(&self) -> f64 {
        let both = self.cells[0].iter().zip(&self.cells[1]);
        let both: Vec<f64> = both.map(|(a, b)| a + b).collect();
        let statistic = 2.0
            * (self.bimod_likelihood(&self.cells[0]) + self.bimod_likelihood(&self.cells[1])
                - self.bimod_likelihood(&both));
        if statistic.is_nan() {
            return statistic;
        }
        if statistic == f64::INFINITY {
            return 0.0;
        }
        let half = statistic.max(0.0) / 2.0;
        // Upper tail of the chi-squared distribution with 3 degrees of freedom.
        half.sqrt().compl_error() + (4.0 * half / PI).sqrt() * (-half).exp()
    }

    fn bimod_likelihood(&self, cells: &[f64]) -> f64 {
        let first = self.value.partition_point(|&v| v <= 0.0);
        let (values, positive) = (&self.value[first..], &cells[first..]);
        let n: f64 = cells.iter().sum();
        let n_positive: f64 = positive.iter().sum();
        let fraction = (n_positive / n).clamp(1e-5, 1.0 - 1e-5);
        let likelihood = (n - n_positive) * (1.0 - fraction).ln() + n_positive * fraction.ln();
        if n_positive == 0.0 {
            return likelihood;
        }
        let (_, mean, mut variance) = moments(values, positive);
        if n_positive == 1.0 {
            variance = 1.0;
        } else if variance == 0.0 {
            return f64::INFINITY;
        }
        let density = |v: f64| ((2.0 * PI * variance).ln() + (v - mean).powi(2) / variance) / 2.0;
        let densities = values.iter().zip(positive).map(|(&v, c)| c * density(v));
        likelihood - densities.sum::<f64>()
    }

    /// Likelihood ratio test of the logistic regression of the group.
    fn logistic(&self) -> f64 {
        if self.value.len() == 1 {
            return 1.0;
        }
        let [n1, n2] = self.size;
        let null = -2.0 * (n1 * (n1 / (n1 + n2)).ln() + n2 * (n2 / (n1 + n2)).ln());
        let counts = || self.cells[0].iter().zip(&self.cells[1]);
        // glm starts from the probabilities 0.25 and 0.75.
        let mut weight: Vec<f64> = counts().map(|(one, two)| 0.1875 * (one + two)).collect();
        let start = 3f64.ln() + 0.25 / 0.1875;
        let mut working: Vec<f64> = counts()
            .map(|(one, two)| (two - one) / (one + two) * start)
            .collect();
        let (mut old, mut deviance) = (-2.0 * (n1 + n2) * 0.75f64.ln(), 0.0);
        for _ in 0..GLM_ITERATIONS {
            let (mut sum, mut center, mut level) = (0.0, 0.0, 0.0);
            for ((w, v), z) in weight.iter().zip(&self.value).zip(&working) {
                sum += w;
                center += w * v;
                level += w * z;
            }
            center /= sum;
            level /= sum;
            let (mut cross, mut square) = (0.0, 0.0);
            for ((w, v), z) in weight.iter().zip(&self.value).zip(&working) {
                cross += w * (v - center) * z;
                square += w * (v - center).powi(2);
            }
            deviance = 0.0;
            for (i, (one, two)) in counts().enumerate() {
                let eta = level + cross / square * (self.value[i] - center);
                let odds = match eta {
                    e if e > 30.0 => 1.0 / f64::EPSILON,
                    e if e < -30.0 => f64::EPSILON,
                    e => e.exp(),
                };
                let (p, q) = (odds / (1.0 + odds), 1.0 / (1.0 + odds));
                deviance -= 2.0 * (one * q.ln() + two * p.ln());
                weight[i] = (one + two) * p * q;
                working[i] = eta + (two * q - one * p) / weight[i];
            }
            if converged(deviance, old) {
                break;
            }
            old = deviance;
        }
        ((null - deviance).abs() / 2.0).sqrt().compl_error()
    }

    fn can_be_fitted(&self) -> bool {
        let expressed = self.cells.iter().map(|cells| {
            let known = cells.iter().zip(&self.value).filter(|(_, &v)| v > 0.0);
            known.map(|(c, _)| c).sum::<f64>()
        });
        self.value.len() > 1 && expressed.fold(0.0, f64::max) >= 3.0
    }

    /// The means of the two sides and the p-value of their difference, with a Poisson
    /// distribution or, with `theta`, a negative binomial. It can start from the given
    /// means.
    fn fit(&self, theta: Option<f64>, start: Option<[f64; 2]>) -> ([f64; 2], f64) {
        let poisson = |v: f64, m: f64| x_ln_y(v, v / m) - (v - m);
        let deviance_of = |mean: [f64; 2]| {
            self.sum(mean, |v, m| match theta {
                None => 2.0 * poisson(v, m),
                Some(t) => 2.0 * (v * (v.max(1.0) / m).ln() - (v + t) * ((v + t) / (m + t)).ln()),
            })
        };
        let average = [0, 1].map(|side| {
            let sum = self.cells[side].iter().zip(&self.value);
            sum.map(|(c, v)| c * v).sum::<f64>() / self.size[side]
        });
        let step = |mean: [f64; 2]| {
            [0, 1].map(|side| {
                let m = mean[side];
                let weight = self.size[side] * m / theta.map_or(1.0, |t| 1.0 + m / t);
                (weight, m.ln() + (average[side] - m) / m)
            })
        };
        let (mut old, mut state) = (0.0, [(0.0, 0.0); 2]);
        if let Some(mean) = start {
            old = deviance_of(mean);
            state = step(mean);
        } else {
            for (side, (weight, eta)) in state.iter_mut().enumerate() {
                for (c, &v) in self.cells[side].iter().zip(&self.value) {
                    let first = v + 0.1;
                    *weight += c * first;
                    *eta += c * (first * first.ln() + v - first);
                    old += 2.0 * c * poisson(v, first);
                }
                *eta /= *weight;
            }
        }
        let mut iteration = 1;
        let mean = loop {
            let mean = state.map(|(_, eta)| eta.exp().max(f64::EPSILON));
            let deviance = deviance_of(mean);
            if iteration == GLM_ITERATIONS || converged(deviance, old) {
                break mean;
            }
            old = deviance;
            state = step(mean);
            iteration += 1;
        };
        let [(weight1, eta1), (weight2, eta2)] = state;
        let z = (eta2 - eta1).abs() / (1.0 / weight1 + 1.0 / weight2).sqrt();
        (mean, 2.0 * tail(z))
    }

    /// Sum over the cells of a function of the value and the mean of its side.
    fn sum(&self, mean: [f64; 2], f: impl Fn(f64, f64) -> f64) -> f64 {
        let mut sum = 0.0;
        for (cells, m) in self.cells.iter().zip(mean) {
            for (&c, &v) in cells.iter().zip(&self.value) {
                if c > 0.0 {
                    sum += c * f(v, m);
                }
            }
        }
        sum
    }

    fn negative_binomial(&self) -> Option<f64> {
        if !self.can_be_fitted() {
            return None;
        }
        let n = self.size[0] + self.size[1];
        // The iterations of MASS::theta.ml.
        let theta_of = |mean: [f64; 2]| {
            let mut theta = n / self.sum(mean, |v, m| (v / m - 1.0).powi(2));
            for _ in 1..GLM_ITERATIONS {
                theta = theta.abs();
                let (digamma, trigamma) = (theta.digamma(), theta.trigamma());
                let score = self.sum(mean, |v, m| {
                    (theta + v).digamma() - digamma + theta.ln() + 1.0
                        - (theta + m).ln()
                        - (v + theta) / (m + theta)
                });
                let information = self.sum(mean, |v, m| {
                    trigamma - (theta + v).trigamma() - 1.0 / theta + 2.0 / (m + theta)
                        - (v + theta) / (m + theta).powi(2)
                });
                let change = score / information;
                theta += change;
                if change.abs() <= f64::EPSILON.powf(0.25) {
                    break;
                }
            }
            theta.max(0.0)
        };
        let ln_gamma = |x: f64| Gamma::ln_gamma(x).0;
        let likelihood_of = |theta: f64, mean: [f64; 2]| {
            let constant = theta * theta.ln() - ln_gamma(theta);
            self.sum(mean, |v, m| {
                ln_gamma(theta + v) - ln_gamma(v + 1.0) + constant + x_ln_y(v, m)
                    - (theta + v) * (theta + m).ln()
            })
        };

        let (mut mean, _) = self.fit(None, None);
        let (mut theta, mut p) = (theta_of(mean), f64::NAN);
        let mut likelihood = likelihood_of(theta, mean);
        let scale = (2.0 * (n - 2.0).max(1.0)).sqrt();
        let (mut old, mut change) = (likelihood + 2.0 * scale, 1.0f64);
        for _ in 0..GLM_ITERATIONS {
            if !(theta > 0.0 && theta.is_finite()) {
                return None; // glm.nb fails and Seurat leaves the gene out
            }
            if (old - likelihood).abs() / scale + change.abs() <= GLM_EPSILON {
                break;
            }
            let (next, p_value) = self.fit(Some(theta), Some(mean));
            p = p_value;
            let next_theta = theta_of(mean);
            change = theta - next_theta;
            (theta, mean, old) = (next_theta, next, likelihood);
            likelihood = likelihood_of(theta, mean);
        }
        Some(p).filter(|p| !p.is_nan())
    }
}

fn converged(deviance: f64, old: f64) -> bool {
    (deviance - old).abs() / (deviance.abs() + 0.1) < GLM_EPSILON
}

fn x_ln_y(x: f64, y: f64) -> f64 {
    if x == 0.0 {
        0.0
    } else {
        x * y.ln()
    }
}

/// Number of cells, mean and variance. There are no rounding errors in the variance if
/// there is only one value.
pub(crate) fn moments(values: &[f64], cells: &[f64]) -> (f64, f64, f64) {
    let used = || values.iter().zip(cells).filter(|(_, &c)| c > 0.0);
    let n: f64 = cells.iter().sum();
    let mut distinct = used();
    if let (Some((&only, _)), None) = (distinct.next(), distinct.next()) {
        return (n, only, 0.0);
    }
    let mean = used().map(|(v, c)| c * v).sum::<f64>() / n;
    let squares: f64 = used().map(|(v, c)| c * (v - mean).powi(2)).sum();
    (n, mean, squares / (n - 1.0))
}

/// Two-sided p-value of the t-test with different variances. Each side has its number
/// of cells, mean and variance.
pub(crate) fn welch(one: (f64, f64, f64), two: (f64, f64, f64)) -> f64 {
    let (error_1, error_2) = (one.2 / one.0, two.2 / two.0);
    let sum = error_1 + error_2;
    if sum.is_nan() || sum <= 0.0 {
        return f64::NAN;
    }
    let df = sum * sum / (error_1 * error_1 / (one.0 - 1.0) + error_2 * error_2 / (two.0 - 1.0));
    let t2 = (one.1 - two.1).powi(2) / sum;
    let half = df / 2.0;
    let beta = half.ln_beta(0.5);
    if t2 < 1.0 {
        // df / (df + t2) is too close to 1 to be precise, and the p-value is not small.
        return 1.0 - (t2 / (df + t2)).inc_beta(0.5, half, beta);
    }
    (df / (df + t2)).inc_beta(half, 0.5, beta)
}

/// The positions that `sample(n, size)` takes in R after `set.seed(1)`.
pub(crate) fn sample_of_r(n: usize, size: usize) -> Vec<usize> {
    let mut seed = 1u32;
    let mut next = || {
        seed = seed.wrapping_mul(69069).wrapping_add(1);
        seed
    };
    (0..51).for_each(|_| {
        next();
    });
    // R fills the state of the generator, that is recovered here from the numbers that
    // it would have given.
    let mut generator = Mt::from([0; 624].map(|_: u32| {
        let mut y = next();
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^ (y >> 18)
    }));
    let mut positions: Vec<_> = (0..n).collect();
    (0..size)
        .map(|_| {
            let left = positions.len();
            let bits = usize::BITS - (left - 1).leading_zeros();
            let chosen = loop {
                let pieces = (0..=bits).step_by(16);
                let value = pieces.fold(0usize, |v, _| {
                    v << 16 | (generator.next_u32() >> 16) as usize
                });
                let chosen = value & ((1 << bits) - 1);
                if chosen < left {
                    break chosen;
                }
            };
            positions.swap_remove(chosen)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::{sample_of_r, welch};

    #[test]
    fn welch_tails() {
        // The answers are of R, for example 2 * pt(-8, 1000).
        for (t, df, want) in [
            (8.0, 1000.0, 3.42666148239148e-15),
            (0.01, 10.0, 0.992217974990971),
            (0.9, 6.0, 0.402795234053857),
            (1.1, 300.0, 0.272214010302037),
            (30.0, 500.0, 7.21428888842829e-114),
        ] {
            // Two groups of the same size and variance have 2 * n - 2 degrees of freedom.
            let n: f64 = df / 2.0 + 1.0;
            let got = welch((n, t * (2.0 / n).sqrt(), 1.0), (n, 0.0, 1.0));
            assert!((got / want - 1.0).abs() < 1e-11, "{t} {df}: {got}");
        }
    }

    #[test]
    fn sample() {
        // set.seed(1); sample(10) - 1
        assert_eq!(sample_of_r(10, 10), [8, 3, 6, 0, 1, 4, 2, 9, 5, 7]);
        // set.seed(1); sample(100000, 3) - 1
        assert_eq!(sample_of_r(100_000, 3), [24387, 59520, 43306]);
    }
}
