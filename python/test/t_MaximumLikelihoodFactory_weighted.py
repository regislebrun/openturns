#! /usr/bin/env python

import os
import openturns as ot
import openturns.testing as ott

# A file-backed Study needs a libxml2-enabled build
HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

ot.TESTPREAMBLE()
ot.RandomGenerator.SetSeed(0)

sample = ot.Normal(0.5, 2.0).getSample(50)
factory = ot.MaximumLikelihoodFactory(ot.Normal())

# The weighted maximum likelihood of a Normal distribution has a closed form:
# the weighted mean, and the variance whose divisor is the total weight.
weights = ot.Point([1.0, 2.0, 1.0, 0.0, 3.0] + [1.0] * 45)
totalWeight = 0.0
for i in range(sample.getSize()):
    totalWeight += weights[i]
mean = 0.0
for i in range(sample.getSize()):
    mean += weights[i] * sample[i][0]
mean /= totalWeight
variance = 0.0
for i in range(sample.getSize()):
    variance += weights[i] * (sample[i][0] - mean) ** 2
variance /= totalWeight
expected = ot.Point([mean, variance**0.5])

observed = factory.build(sample, weights).getParameter()
ott.assert_almost_equal(
    observed, expected, 1.0e-4, 1.0e-6, "the weighted estimate must match the closed form"
)

# Unit weights give the unweighted estimate
unitWeights = ot.Point([1.0] * sample.getSize())
ott.assert_almost_equal(
    factory.build(sample, unitWeights).getParameter(),
    factory.build(sample).getParameter(),
    1.0e-4,
    1.0e-6,
    "unit weights must give the unweighted estimate",
)

# Integer weights are the same as repeating the observations
expanded = ot.Sample(0, 1)
for i in range(sample.getSize()):
    for j in range(int(weights[i])):
        expanded.add(sample[i])
ott.assert_almost_equal(
    factory.build(expanded).getParameter(),
    expected,
    1.0e-4,
    1.0e-6,
    "the expanded sample must give the same estimate as the integer weights",
)

# A zero weight removes the observation from the objective
positiveWeights = ot.Point([1.0, 2.0, 0.0, 0.0, 3.0] + [1.0] * 45)
subsample = ot.Sample(0, 1)
for i in range(sample.getSize()):
    for j in range(int(positiveWeights[i])):
        subsample.add(sample[i])
ott.assert_almost_equal(
    factory.build(sample, positiveWeights).getParameter(),
    factory.build(subsample).getParameter(),
    1.0e-4,
    1.0e-6,
    "a zero weight must remove the observation from the objective",
)

# The weights are not uniform, so the estimate is different from the unweighted one
assert abs(observed[0] - factory.build(sample).getParameter()[0]) > 1.0e-3

# The weight validation rejects any input which would give nan weights after the
# normalization: a negative value or a nan fails the nonnegativity check written
# in its negated form, an infinity passes it but is caught by the finiteness
# check, and an infinite weight would turn the total weight into inf, giving nan
# normalized weights.
with ott.assert_raises(Exception):
    factory.build(sample, ot.Point([1.0, -1.0] + [1.0] * 48))
with ott.assert_raises(Exception):
    factory.build(sample, ot.Point([float("nan")] + [1.0] * 49))
with ott.assert_raises(Exception):
    factory.build(sample, ot.Point([float("inf")] + [1.0] * 49))
# A total weight of zero makes the normalization undefined
with ott.assert_raises(Exception):
    factory.build(sample, ot.Point([0.0] * sample.getSize()))
# The weights must have one value per observation
with ott.assert_raises(Exception):
    factory.build(sample, ot.Point([1.0] * (sample.getSize() - 1)))
with ott.assert_raises(Exception):
    factory.build(ot.Sample(0, 1), ot.Point())

# The default configuration of the fallback comes from the ResourceMap
assert not factory.getUseMultiStart()
assert factory.getMultiStartNbPoints() == 10

# A single starting point is the warm starting point alone, which is the first
# attempt, so it is not a fallback
factory.setUseMultiStart(True)
assert factory.getUseMultiStart()
factory.setMultiStartNbPoints(4)
assert factory.getMultiStartNbPoints() == 4
with ott.assert_raises(Exception):
    factory.setMultiStartNbPoints(1)
with ott.assert_raises(Exception):
    factory.setMultiStartNbPoints(0)

# Closed bounds whose dimension matches the one of the parameters do not change
# a successful estimate, with the flag on or off
factory.setOptimizationBounds(ot.Interval([-5.0, 0.1], [5.0, 5.0]))
withFlagOn = factory.build(sample, weights).getParameter()
factory.setUseMultiStart(False)
withoutFlagOn = factory.build(sample, weights).getParameter()
ott.assert_almost_equal(
    withFlagOn,
    withoutFlagOn,
    1.0e-4,
    1.0e-6,
    "the fallback flag must not change a successful estimate",
)

# The starting points of the MultiStart are deterministic: they come from a
# scrambled Sobol sequence whose scrambling is a congruential map driven by a
# ResourceMap key, so two identical calls with the same settings give the same
# estimate
factory.setUseMultiStart(True)
assert factory.build(sample, weights).getParameter() == factory.build(
    sample, weights
).getParameter()

# An optimization over a closed box where no parameter vector is admissible:
# every evaluation of the objective returns the penalty floor, so the optimum
# is rejected and the fallback cannot help. With the flag off, the fallback is
# the derivative free Cobyla retry from the warm starting point; with the flag
# on, it is a MultiStart over low discrepancy starting points in the box. Both
# report the failure.
factory.setUseMultiStart(False)
factory.setOptimizationBounds(ot.Interval([-10.0, -2.0], [10.0, -1.0]))
assert not factory.getUseMultiStart()
with ott.assert_raises(Exception):
    factory.build(sample, weights)
factory.setUseMultiStart(True)
assert factory.getUseMultiStart()
with ott.assert_raises(Exception):
    factory.build(sample, weights)

# With the flag on, a fully penalized optimum is rejected in the unweighted path
# too, and the failure is reported as before. Here the known value of the second
# parameter is inadmissible, so no optimization can succeed, and the bounds do
# not have the dimension of the remaining unknown parameter, so the fallback is
# the Cobyla retry.
factory2 = ot.MaximumLikelihoodFactory(ot.Normal())
factory2.setKnownParameter([1], [-1.5])
factory2.setUseMultiStart(True)
factory2.setOptimizationBounds(ot.Interval([-10.0, -2.0], [10.0, -1.0]))
with ott.assert_raises(Exception):
    factory2.build(sample)

# Without the flag, an unweighted optimization which lands on a fully penalized
# optimum is not rejected, and the failure comes from setting the parameters of
# the distribution at the end of the build, exactly as before the fallback
factory2.setUseMultiStart(False)
with ott.assert_raises(Exception):
    factory2.build(sample)

factory.setOptimizationBounds(ot.Interval())
factory.setUseMultiStart(False)

assert "MaximumLikelihoodFactory" in str(factory)

# Persistence round-trip through a Study
if HAVE_LIBXML2:
    factory.setOptimizationBounds(ot.Interval([-5.0, 0.1], [5.0, 5.0]))
    factory.setUseMultiStart(True)
    factory.setMultiStartNbPoints(7)
    fileName = "t_MaximumLikelihoodFactory_weighted.xml"
    study = ot.Study(fileName)
    study.add("factory", factory)
    study.save()
    study2 = ot.Study(fileName)
    study2.load()
    loaded = ot.MaximumLikelihoodFactory(ot.Normal())
    study2.fillObject("factory", loaded)
    assert loaded.getUseMultiStart()
    assert loaded.getMultiStartNbPoints() == 7
    assert loaded.getOptimizationBounds().getDimension() == 2
    os.remove(fileName)
