package decoflex

import (
	"cmp"
	"encoding/binary"
	"math"
	"math/bits"
	"slices"

	"gonum.org/v1/gonum/mathext"
	"gonum.org/v1/gonum/mathext/prng"
)

// Test is a test for the markers, with its name in Seurat.
type Test string

const (
	Wilcoxon           Test = "wilcox"
	WelchT             Test = "t"
	Bimod              Test = "bimod"    // likelihood ratio for values with many zeros
	NegativeBinomial   Test = "negbinom" // regression of the counts
	Poisson            Test = "poisson"  // regression of the counts
	LogisticRegression Test = "LR"       // of the group
)

// notTested marks the genes that Seurat leaves out of a test. The ones without a
// p-value have NaN.
const notTested = 2

// Limits of glm in R.
const (
	glmEpsilon    = 1e-8
	glmIterations = 25
	epsilon       = 0x1p-52
)

// geneValues has the distinct values of a gene, and the number of cells of a group
// and of the rest with each of them.
//
// The regressions of its tests repeat the iterations of glm and MASS::glm.nb,
// because the p-values of the genes that are only in one of the sides depend on
// where they stop.
type geneValues struct {
	value []float64
	cells [2][]float64
	size  [2]float64
}

func newGeneValues(values []groupValue, group int, size, rest float64) *geneValues {
	slices.SortFunc(values, func(a, b groupValue) int { return cmp.Compare(a.value, b.value) })
	g := &geneValues{size: [2]float64{size, rest}}
	add := func(value, one, two float64) {
		if one+two > 0 {
			g.value = append(g.value, value)
			g.cells[0], g.cells[1] = append(g.cells[0], one), append(g.cells[1], two)
		}
	}
	zeros := g.size
	for _, v := range values {
		if v.group == group {
			zeros[0]--
		} else {
			zeros[1]--
		}
	}
	placed := false
	for from := 0; from < len(values); {
		value, count := values[from].value, [2]float64{}
		for ; from < len(values) && values[from].value == value; from++ {
			if values[from].group == group {
				count[0]++
			} else {
				count[1]++
			}
		}
		if value > 0 && !placed {
			add(0, zeros[0], zeros[1])
			placed = true
		}
		add(value, count[0], count[1])
	}
	if !placed {
		add(0, zeros[0], zeros[1])
	}
	return g
}

func (g *geneValues) pValue(test Test) float64 {
	switch test {
	case WelchT:
		return g.welch()
	case Bimod:
		return g.bimod()
	case NegativeBinomial:
		return g.negativeBinomial()
	case Poisson:
		if !g.canBeFitted() {
			return notTested
		}
		_, p := g.fit(0, nil)
		return p
	default:
		return g.logistic()
	}
}

// moments does not leave rounding errors in the variance if there is one value.
func moments(values, cells []float64) (n, mean, variance float64) {
	distinct := 0
	for i, c := range cells {
		if c > 0 {
			n += c
			mean += c * values[i]
			distinct++
		}
	}
	mean /= n
	if distinct == 1 {
		return n, values[slices.IndexFunc(cells, func(c float64) bool { return c > 0 })], 0
	}
	for i, c := range cells {
		variance += c * (values[i] - mean) * (values[i] - mean)
	}
	return n, mean, variance / (n - 1)
}

func (g *geneValues) welch() float64 {
	n1, mean1, variance1 := moments(g.value, g.cells[0])
	n2, mean2, variance2 := moments(g.value, g.cells[1])
	return welch(n1, mean1, variance1, n2, mean2, variance2)
}

// welch is the two-sided p-value of the t-test with different variances.
func welch(n1, mean1, variance1, n2, mean2, variance2 float64) float64 {
	error1, error2 := variance1/n1, variance2/n2
	sum := error1 + error2
	if !(sum > 0) {
		return math.NaN()
	}
	df := sum * sum / (error1*error1/(n1-1) + error2*error2/(n2-1))
	t2 := (mean1 - mean2) * (mean1 - mean2) / sum
	if t2 < 1 {
		// df/(df+t2) is too close to 1 to be precise, and the p-value is not small.
		return 1 - mathext.RegIncBeta(0.5, df/2, t2/(df+t2))
	}
	return mathext.RegIncBeta(df/2, 0.5, df/(df+t2))
}

func (g *geneValues) bimod() float64 {
	both := make([]float64, len(g.value))
	for i := range both {
		both[i] = g.cells[0][i] + g.cells[1][i]
	}
	statistic := 2 * (g.bimodLikelihood(g.cells[0]) + g.bimodLikelihood(g.cells[1]) -
		g.bimodLikelihood(both))
	if math.IsNaN(statistic) {
		return statistic
	}
	if math.IsInf(statistic, 1) {
		return 0
	}
	statistic = max(statistic, 0)
	// Upper tail of the chi-squared distribution with 3 degrees of freedom.
	return math.Erfc(math.Sqrt(statistic/2)) +
		math.Sqrt(2*statistic/math.Pi)*math.Exp(-statistic/2)
}

func (g *geneValues) bimodLikelihood(cells []float64) float64 {
	first := slices.IndexFunc(g.value, func(v float64) bool { return v > 0 })
	if first < 0 {
		first = len(g.value)
	}
	values, positive := g.value[first:], cells[first:]
	n, nPositive := 0.0, 0.0
	for i, c := range cells {
		n += c
		if i >= first {
			nPositive += c
		}
	}
	fraction := min(max(nPositive/n, 1e-5), 1-1e-5)
	likelihood := (n-nPositive)*math.Log(1-fraction) + nPositive*math.Log(fraction)
	if nPositive == 0 {
		return likelihood
	}
	_, mean, variance := moments(values, positive)
	if nPositive == 1 {
		variance = 1
	} else if variance == 0 {
		return math.Inf(1)
	}
	for i, c := range positive {
		likelihood -= c * (math.Log(2*math.Pi*variance) + (values[i]-mean)*(values[i]-mean)/variance) / 2
	}
	return likelihood
}

// logistic is the likelihood ratio test of the logistic regression of the group.
func (g *geneValues) logistic() float64 {
	m := len(g.value)
	if m == 1 {
		return 1
	}
	n1, n2 := g.size[0], g.size[1]
	null := -2 * (n1*math.Log(n1/(n1+n2)) + n2*math.Log(n2/(n1+n2)))
	// glm starts from the probabilities 0.25 and 0.75.
	weight, working := make([]float64, m), make([]float64, m)
	for i := range weight {
		one, two := g.cells[0][i], g.cells[1][i]
		weight[i] = 0.1875 * (one + two)
		working[i] = (two - one) / (one + two) * (math.Log(3) + 0.25/0.1875)
	}
	old, deviance := -2*(n1+n2)*math.Log(0.75), 0.0
	for range glmIterations {
		sum, center, level := 0.0, 0.0, 0.0
		for i, w := range weight {
			sum += w
			center += w * g.value[i]
			level += w * working[i]
		}
		center, level = center/sum, level/sum
		cross, square := 0.0, 0.0
		for i, w := range weight {
			d := g.value[i] - center
			cross += w * d * working[i]
			square += w * d * d
		}
		deviance = 0
		for i, v := range g.value {
			one, two := g.cells[0][i], g.cells[1][i]
			eta := level + cross/square*(v-center)
			odds := math.Exp(eta)
			if eta > 30 {
				odds = 1 / epsilon
			} else if eta < -30 {
				odds = epsilon
			}
			p, q := odds/(1+odds), 1/(1+odds)
			deviance -= 2 * (one*math.Log(q) + two*math.Log(p))
			weight[i] = (one + two) * p * q
			working[i] = eta + (two*q-one*p)/weight[i]
		}
		if math.Abs(deviance-old)/(math.Abs(deviance)+0.1) < glmEpsilon {
			break
		}
		old = deviance
	}
	return math.Erfc(math.Sqrt(math.Abs(null-deviance) / 2))
}

func (g *geneValues) canBeFitted() bool {
	expressed := [2]float64{}
	for i, v := range g.value {
		if v > 0 {
			expressed[0] += g.cells[0][i]
			expressed[1] += g.cells[1][i]
		}
	}
	return len(g.value) > 1 && max(expressed[0], expressed[1]) >= 3
}

func xLogY(x, y float64) float64 {
	if x == 0 {
		return 0
	}
	return x * math.Log(y)
}

// fit returns the means of the two sides and the p-value of their difference, with
// a Poisson distribution or, if theta is not 0, a negative binomial. It can start
// from the given means.
func (g *geneValues) fit(theta float64, start *[2]float64) (mean [2]float64, p float64) {
	devianceOf := func(mean [2]float64) (sum float64) {
		for side, m := range mean {
			for i, c := range g.cells[side] {
				if v := g.value[i]; theta == 0 {
					sum += 2 * c * (xLogY(v, v/m) - (v - m))
				} else {
					sum += 2 * c * (v*math.Log(max(1, v)/m) - (v+theta)*math.Log((v+theta)/(m+theta)))
				}
			}
		}
		return sum
	}
	var average, weight, eta [2]float64
	for side := range average {
		for i, c := range g.cells[side] {
			average[side] += c * g.value[i] / g.size[side]
		}
	}
	step := func(mean [2]float64) {
		for side, m := range mean {
			weight[side] = g.size[side] * m
			if theta != 0 {
				weight[side] /= 1 + m/theta
			}
			eta[side] = math.Log(m) + (average[side]-m)/m
		}
	}
	old := 0.0
	if start != nil {
		old = devianceOf(*start)
		step(*start)
	} else {
		for side := range eta {
			for i, c := range g.cells[side] {
				v, first := g.value[i], g.value[i]+0.1
				weight[side] += c * first
				eta[side] += c * (first*math.Log(first) + v - first)
				old += 2 * c * (xLogY(v, v/first) - (v - first))
			}
			eta[side] /= weight[side]
		}
	}
	for i := 1; ; i++ {
		mean = [2]float64{max(math.Exp(eta[0]), epsilon), max(math.Exp(eta[1]), epsilon)}
		deviance := devianceOf(mean)
		if i == glmIterations || math.Abs(deviance-old)/(math.Abs(deviance)+0.1) < glmEpsilon {
			break
		}
		old = deviance
		step(mean)
	}
	z := math.Abs(eta[1]-eta[0]) / math.Sqrt(1/weight[0]+1/weight[1])
	return mean, 2 * tail(z)
}

// digamma is more precise than the one of gonum, that has errors of 5e-11 for small
// values.
func digamma(x float64) float64 {
	sum := 0.0
	for ; x < 20; x++ {
		sum += 1 / x
	}
	return mathext.Digamma(x) - sum
}

func (g *geneValues) negativeBinomial() float64 {
	if !g.canBeFitted() {
		return notTested
	}
	n := g.size[0] + g.size[1]
	each := func(mean [2]float64, do func(cells, v, m float64)) {
		for side, m := range mean {
			for i, c := range g.cells[side] {
				if c > 0 {
					do(c, g.value[i], m)
				}
			}
		}
	}
	trigamma := func(x float64) float64 { return mathext.Zeta(2, x) }
	// The iterations of MASS::theta.ml.
	thetaOf := func(mean [2]float64) float64 {
		sum := 0.0
		each(mean, func(c, v, m float64) { sum += c * (v/m - 1) * (v/m - 1) })
		theta := n / sum
		for i, change := 1, 1.0; i < glmIterations && math.Abs(change) > 0x1p-13; i++ {
			theta = math.Abs(theta)
			score, information := 0.0, 0.0
			digamma0, trigamma0 := digamma(theta), trigamma(theta)
			each(mean, func(c, v, m float64) {
				score += c * (digamma(theta+v) - digamma0 + math.Log(theta) + 1 -
					math.Log(theta+m) - (v+theta)/(m+theta))
				information += c * (trigamma0 - trigamma(theta+v) - 1/theta + 2/(m+theta) -
					(v+theta)/((m+theta)*(m+theta)))
			})
			change = score / information
			theta += change
		}
		return max(theta, 0)
	}
	likelihoodOf := func(theta float64, mean [2]float64) (sum float64) {
		gamma0, _ := math.Lgamma(theta)
		each(mean, func(c, v, m float64) {
			gamma, _ := math.Lgamma(theta + v)
			factorial, _ := math.Lgamma(v + 1)
			sum += c * (gamma - gamma0 - factorial + theta*math.Log(theta) + xLogY(v, m) -
				(theta+v)*math.Log(theta+m))
		})
		return sum
	}

	p := float64(notTested)
	mean, _ := g.fit(0, nil)
	theta := thetaOf(mean)
	likelihood, scale := likelihoodOf(theta, mean), math.Sqrt(2*max(1, n-2))
	old, change := likelihood+2*scale, 1.0
	for range glmIterations {
		if !(theta > 0) || math.IsInf(theta, 0) {
			return notTested // glm.nb fails and Seurat leaves the gene out
		}
		if math.Abs(old-likelihood)/scale+math.Abs(change) <= glmEpsilon {
			break
		}
		var next [2]float64
		next, p = g.fit(theta, &mean)
		nextTheta := thetaOf(mean)
		change, theta, mean = theta-nextTheta, nextTheta, next
		old, likelihood = likelihood, likelihoodOf(theta, mean)
	}
	if math.IsNaN(p) {
		return notTested
	}
	return p
}

// sampleOfR returns the positions that sample(n, size) takes in R after
// set.seed(1).
func sampleOfR(n, size int) []int {
	seed := uint32(1)
	for range 51 {
		seed = 69069*seed + 1
	}
	var state []byte
	for range 624 {
		seed = 69069*seed + 1
		state = binary.BigEndian.AppendUint32(state, seed)
	}
	generator := prng.NewMT19937()
	if err := generator.UnmarshalBinary(binary.BigEndian.AppendUint32(state, 624)); err != nil {
		panic(err) // the size of the state is not the one of gonum
	}
	positions, out := make([]int, n), make([]int, size)
	for i := range positions {
		positions[i] = i
	}
	for i := range out {
		width := bits.Len(uint(n - 1))
		chosen := n
		for chosen >= n {
			chosen = 0
			for bit := 0; bit <= width; bit += 16 {
				chosen = chosen<<16 | int(generator.Uint32()>>16)
			}
			chosen &= 1<<width - 1
		}
		n--
		out[i] = positions[chosen]
		positions[chosen] = positions[n]
	}
	return out
}
