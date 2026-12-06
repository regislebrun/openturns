//                                               -*- C++ -*-
/**
 *  @brief Maximum likelihood estimation
 *
 *  Copyright 2005-2027 Airbus-EDF-IMACS-ONERA-Phimeca
 *
 *  This library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with this library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#include <iomanip>
#include <fstream>
#include "openturns/MaximumLikelihoodFactory.hxx"
#include "openturns/Description.hxx"
#include "openturns/Exception.hxx"
#include "openturns/OTconfig.hxx"
#include "openturns/Log.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/TNC.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Matrix.hxx"
#include "openturns/EvaluationImplementation.hxx"
#include "openturns/GradientImplementation.hxx"
#include "openturns/Normal.hxx"
#include "openturns/BootstrapExperiment.hxx"
#include "openturns/KernelSmoothing.hxx"
#include "openturns/Cobyla.hxx"
#include "openturns/MultiStart.hxx"
#include "openturns/LowDiscrepancyExperiment.hxx"
#include "openturns/SobolSequence.hxx"
#include "openturns/JointDistribution.hxx"
#include "openturns/Uniform.hxx"
#include "openturns/Interval.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(MaximumLikelihoodFactory)

static const Factory<MaximumLikelihoodFactory> Factory_MaximumLikelihoodFactory;

/* Default constructor */
MaximumLikelihoodFactory::MaximumLikelihoodFactory()
  : DistributionFactoryImplementation()
{
  configureFallbackFromResourceMap();
}

/* Parameters constructor */
MaximumLikelihoodFactory::MaximumLikelihoodFactory(const Distribution & distribution)
  : DistributionFactoryImplementation()
  , distribution_(distribution)
{
  // Initialize optimization solver parameter using the ResourceMap
  String solverName(ResourceMap::GetAsString("MaximumLikelihoodFactory-DefaultOptimizationAlgorithm"));
  solver_ = OptimizationAlgorithm::GetByName(solverName);
  if (solverName == "TNC")
    solver_.setCheckStatus(false);
  solver_.setMaximumCallsNumber(ResourceMap::GetAsUnsignedInteger("MaximumLikelihoodFactory-MaximumCallsNumber"));
  solver_.setMaximumAbsoluteError(ResourceMap::GetAsScalar("MaximumLikelihoodFactory-MaximumAbsoluteError"));
  solver_.setMaximumRelativeError(ResourceMap::GetAsScalar("MaximumLikelihoodFactory-MaximumRelativeError"));
  solver_.setMaximumResidualError(ResourceMap::GetAsScalar("MaximumLikelihoodFactory-MaximumObjectiveError"));
  solver_.setMaximumConstraintError(ResourceMap::GetAsScalar("MaximumLikelihoodFactory-MaximumConstraintError"));
  configureFallbackFromResourceMap();
}

/* Configure the fallback policy of the optimization from the ResourceMap */
void MaximumLikelihoodFactory::configureFallbackFromResourceMap()
{
  useMultiStart_ = ResourceMap::GetAsBool("MaximumLikelihoodFactory-DefaultUseMultiStart");
  multiStartNbPoints_ = ResourceMap::GetAsUnsignedInteger("MaximumLikelihoodFactory-DefaultMultiStartNbPoints");
  if (! (multiStartNbPoints_ > 1))
    throw InvalidArgumentException(HERE) << "Error: expected a MaximumLikelihoodFactory-DefaultMultiStartNbPoints value strictly greater than 1, got " << multiStartNbPoints_;
}

/* Virtual constructor */
MaximumLikelihoodFactory * MaximumLikelihoodFactory::clone() const
{
  return new MaximumLikelihoodFactory(*this);
}

/* String converter */
String MaximumLikelihoodFactory::__repr__() const
{
  OSS oss(true);
  oss << "class=" << this->getClassName()
      << " distribution=" << distribution_
      << " solver=" << solver_
      << " useMultiStart=" << useMultiStart_
      << " multiStartNbPoints=" << multiStartNbPoints_;
  return oss;
}

/* String converter */
String MaximumLikelihoodFactory::__str__(const String & ) const
{
  return this->getClassName();
}

class LogLikelihoodEvaluation : public EvaluationImplementation
{
public:
  LogLikelihoodEvaluation(const Sample & sample,
                          const Distribution & distribution,
                          const Point & knownParameterValues,
                          const Indices & knownParameterIndices,
                          const Point & normalizedWeights = Point())
    : EvaluationImplementation()
    , sample_(sample)
    , distribution_(distribution)
    , knownParameterValues_(knownParameterValues)
    , knownParameterIndices_(knownParameterIndices)
    , normalizedWeights_(normalizedWeights)
  {
    // build the unknown indices
    const UnsignedInteger effectiveParameterSize = distribution.getParameter().getSize();
    for (UnsignedInteger j = 0; j < effectiveParameterSize; ++ j)
    {
      if (!knownParameterIndices_.contains(j))
        unknownParameterIndices_.add(j);
    }
  }

  LogLikelihoodEvaluation * clone() const override
  {
    return new LogLikelihoodEvaluation(*this);
  }

  UnsignedInteger getInputDimension() const override
  {
    return unknownParameterIndices_.getSize();
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

  Description getInputDescription() const override
  {
    return Description::BuildDefault(getInputDimension(), "theta");
  }

  Description getOutputDescription() const override
  {
    return Description(1, "lh");
  }

  Description getDescription() const override
  {
    Description description(getInputDescription());
    description.add(getOutputDescription());
    return description;
  }

  Point operator() (const Point & parameter) const override
  {
    Scalar result = 0.0;
    // Define conditioned distribution
    Distribution distribution(distribution_);
    Point effectiveParameter(distribution.getParameter());
    // set unknown values
    UnsignedInteger unknownParameterSize = unknownParameterIndices_.getSize();
    for (UnsignedInteger j = 0; j < unknownParameterSize; ++ j)
    {
      effectiveParameter[unknownParameterIndices_[j]] = parameter[j];
    }
    // set known values
    UnsignedInteger knownParametersSize = knownParameterIndices_.getSize();
    for (UnsignedInteger j = 0; j < knownParametersSize; ++ j)
    {
      effectiveParameter[knownParameterIndices_[j]] = knownParameterValues_[j];
    }
    try
    {
      distribution.setParameter(effectiveParameter);
    }
    // An invalid parameter vector is penalized, and the optimizer keeps
    // exploring; any other exception is a real error and must propagate, so
    // the catch is deliberately narrow.
    catch (const InvalidArgumentException &)
    {
      return {-SpecFunc::LogMaxScalar};
    }
    catch (const NotSymmetricDefinitePositiveException &)
    {
      return {-SpecFunc::LogMaxScalar};
    }
    // Take into account the mean over sample
    // Parallelization (evaluation over a sample) is handled by distribution_
    const Sample logPdf(distribution.computeLogPDF(sample_));
    if (normalizedWeights_.getSize() == 0)
    {
      result = logPdf.computeMean()[0];
    }
    else
    {
      // Normalized weights sum to 1, so this is the weighted mean of the log
      // PDF and has the same scale as the unweighted objective.
      const UnsignedInteger size = sample_.getSize();
      for (UnsignedInteger i = 0; i < size; ++ i)
        result += normalizedWeights_[i] * logPdf[i][0];
    }
    result = std::max(-SpecFunc::LogMaxScalar, result);
    return {result};
  }

private:
  Sample sample_;
  Distribution distribution_;
  Point knownParameterValues_;
  Indices knownParameterIndices_;
  Indices unknownParameterIndices_;
  Point normalizedWeights_;
};

class LogLikelihoodGradient : public GradientImplementation
{
public:
  LogLikelihoodGradient(const Sample & sample,
                        const Distribution & distribution,
                        const Point & knownParameterValues,
                        const Indices & knownParameterIndices,
                        const Point & normalizedWeights = Point())
    : GradientImplementation()
    , sample_(sample)
    , distribution_(distribution)
    , knownParameterValues_(knownParameterValues)
    , knownParameterIndices_(knownParameterIndices)
    , normalizedWeights_(normalizedWeights)
  {
    // build the unknown indices
    const UnsignedInteger effectiveParameterSize = distribution.getParameter().getSize();
    for (UnsignedInteger j = 0; j < effectiveParameterSize; ++ j)
    {
      if (!knownParameterIndices_.contains(j))
        unknownParameterIndices_.add(j);
    }
  }

  LogLikelihoodGradient * clone() const override
  {
    return new LogLikelihoodGradient(*this);
  }

  UnsignedInteger getInputDimension() const override
  {
    return unknownParameterIndices_.getSize();
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

  Matrix gradient(const Point & parameter) const override
  {
    // Define conditioned distribution
    Distribution distribution(distribution_);
    Point effectiveParameter(distribution.getParameter());
    // set unknown values
    UnsignedInteger unknownParameterSize = unknownParameterIndices_.getSize();
    for (UnsignedInteger j = 0; j < unknownParameterSize; ++ j)
    {
      effectiveParameter[unknownParameterIndices_[j]] = parameter[j];
    }
    // set known values
    UnsignedInteger knownParametersSize = knownParameterIndices_.getSize();
    for (UnsignedInteger j = 0; j < knownParametersSize; ++ j)
    {
      effectiveParameter[knownParameterIndices_[j]] = knownParameterValues_[j];
    }
    // provisional result
    MatrixImplementation result(getInputDimension(), 1);
    try
    {
      distribution.setParameter(effectiveParameter);
    }
    // Same narrow catch as the objective: only an invalid parameter vector is
    // swallowed, other exceptions propagate.
    catch (const InvalidArgumentException &)
    {
      return result;
    }
    catch (const NotSymmetricDefinitePositiveException &)
    {
      return result;
    }

    // Evaluate the gradient
    const Sample logPdfGradientSample(distribution.computeLogPDFGradient(sample_).getMarginal(unknownParameterIndices_));
    Point logPdfGradient;
    if (normalizedWeights_.getSize() == 0)
    {
      logPdfGradient = logPdfGradientSample.computeMean();
    }
    else
    {
      logPdfGradient = Point(unknownParameterSize);
      const UnsignedInteger size = sample_.getSize();
      for (UnsignedInteger i = 0; i < size; ++ i)
      {
        const Scalar weight = normalizedWeights_[i];
        if (weight == 0.0) continue;
        for (UnsignedInteger j = 0; j < unknownParameterSize; ++ j)
          logPdfGradient[j] += weight * logPdfGradientSample[i][j];
      }
    }

    for (UnsignedInteger j = 0; j < unknownParameterSize; ++ j)
      if (!std::isfinite(logPdfGradient[j]))
        return result;

    result = MatrixImplementation(getInputDimension(), 1, logPdfGradient);
    return result;
  }

private:
  Sample sample_;
  Distribution distribution_;
  Point knownParameterValues_;
  Indices knownParameterIndices_;
  Indices unknownParameterIndices_;
  Point normalizedWeights_;
};

namespace
{
/* Build the log likelihood maximization problem of a sample, weighted or not.
 * A fresh evaluation and gradient are built for each attempt, so that the
 * evaluation counter of the objective of the fallback starts at zero and its
 * budget is its own. */
OptimizationProblem buildLogLikelihoodProblem(const Sample & sample,
                                             const Distribution & distribution,
                                             const Point & knownParameterValues,
                                             const Indices & knownParameterIndices,
                                             const Point & normalizedWeights,
                                             const Interval & optimizationBounds,
                                             const Function & optimizationInequalityConstraint)
{
  LogLikelihoodEvaluation evaluationWrapper(sample, distribution, knownParameterValues, knownParameterIndices, normalizedWeights);
  Function logLikelihood(evaluationWrapper.clone());
  LogLikelihoodGradient gradientWrapper(sample, distribution, knownParameterValues, knownParameterIndices, normalizedWeights);
  logLikelihood.setGradient(gradientWrapper.clone());
  OptimizationProblem problem(logLikelihood);
  problem.setMinimization(false);
  problem.setBounds(optimizationBounds);
  problem.setInequalityConstraint(optimizationInequalityConstraint);
  return problem;
}

/* Build the starting points of the MultiStart fallback of an optimization, in
 * startingPointsOut. A closed box is needed: a coordinate open on either side
 * has no finite range to sample, and a coordinate whose bounds are equal has no
 * volume to explore. The bound values of an Interval are always finite numbers,
 * the finiteness of the bound itself is given by its flags, never by
 * std::isfinite, so the flags are what is checked here. The function returns
 * false when the box is not usable. */
Bool buildMultiStartStartingPoints(const Interval & bounds,
                                   const UnsignedInteger dimension,
                                   const UnsignedInteger nbPoints,
                                   const Point & warmStartingPoint,
                                   Sample & startingPointsOut)
{
  const Point lowerBound(bounds.getLowerBound());
  const Point upperBound(bounds.getUpperBound());
  const Interval::BoolCollection finiteLowerBound(bounds.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpperBound(bounds.getFiniteUpperBound());
  for (UnsignedInteger j = 0; j < dimension; ++ j)
  {
    if (! finiteLowerBound[j] || ! finiteUpperBound[j] || ! (lowerBound[j] < upperBound[j]))
      return false;
  }
  // The box distribution, with independent uniform marginals, so that the low
  // discrepancy points fill the whole box.
  JointDistribution::DistributionCollection marginals;
  for (UnsignedInteger j = 0; j < dimension; ++ j)
    marginals.add(Uniform(lowerBound[j], upperBound[j]));
  const JointDistribution boxDistribution(marginals);
  const Distribution box = boxDistribution;
  // MultiStart requires every starting point to belong to the optimization
  // bounds, so the warm starting point is kept only when it is inside the box,
  // and the low discrepancy sample is one point shorter.
  const Bool warmInsideBox = bounds.contains(warmStartingPoint);
  const UnsignedInteger nbLdpPoints = nbPoints - (warmInsideBox ? 1 : 0);
  // The multi digit scrambling of the Sobol sequence is a deterministic
  // congruential map, driven by the SobolSequence-MultidigitMultiplier
  // ResourceMap key and not by the RandomGenerator class, so the same dimension
  // and the same box always give the same starting points. The randomize flag
  // of the experiment would add a random cyclic shift of the points, and is
  // turned off.
  const LowDiscrepancySequence sequence(SobolSequence(dimension, "MULTIDIGIT"));
  LowDiscrepancyExperiment experiment(sequence, box, nbLdpPoints, true);
  experiment.setRandomize(false);
  Point weightsOut;
  const Sample ldpPoints(experiment.generateWithWeights(weightsOut));
  startingPointsOut = Sample(0, dimension);
  if (warmInsideBox)
    startingPointsOut.add(warmStartingPoint);
  for (UnsignedInteger i = 0; i < ldpPoints.getSize(); ++ i)
    startingPointsOut.add(Point(ldpPoints[i]));
  return true;
}
}

Point MaximumLikelihoodFactory::buildParameterImpl(const Sample & sample, const Point & normalizedWeights) const
{
  if (sample.getSize() == 0) throw InvalidArgumentException(HERE) << "Error: cannot build a distribution from an empty sample";
  if (sample.getDimension() != distribution_.getDimension())
    throw InvalidArgumentException(HERE) << "Sample dimension must match distribution dimension, here sample dimension=" << sample.getDimension() << " while distribution dimension=" << distribution_.getDimension();
  if (normalizedWeights.getSize() != 0 && normalizedWeights.getSize() != sample.getSize())
    throw InvalidArgumentException(HERE) << "Error: the weights size must match the sample size, here weights size=" << normalizedWeights.getSize() << " while sample size=" << sample.getSize();

  UnsignedInteger effectiveParameterSize = distribution_.getParameterDimension();
  if (!knownParameterIndices_.check(effectiveParameterSize))
    throw InvalidArgumentException(HERE) << "Error: known indices cannot exceed parameter size";
  if (knownParameterValues_.getSize() != knownParameterIndices_.getSize())
    throw InvalidArgumentException(HERE) << "Error: known values size must match indices";

  // Quick return if all the parameter values are known
  if (knownParameterValues_.getSize() == effectiveParameterSize) return knownParameterValues_;

  const Bool weighted = (normalizedWeights.getSize() != 0);
  if (weighted)
    LOGDEBUG(OSS() << "Weighted maximum likelihood of MaximumLikelihoodFactory with " << sample.getSize() << " observations");
  // A fully penalized optimum is rejected, and the optimization is retried with a
  // fallback, in the weighted path, and in the unweighted path only when the
  // MultiStart fallback is enabled, so that an existing run with the default
  // settings is identical to the previous version.
  const Bool fallbackAllowed = (weighted || useMultiStart_);

  // Define optimization problem
  const OptimizationProblem problem(buildLogLikelihoodProblem(sample, distribution_, knownParameterValues_, knownParameterIndices_, normalizedWeights, optimizationBounds_, optimizationInequalityConstraint_));

  // The unknown entries of the current distribution parameter, used as a
  // starting point when the configured solver carries a starting point of a
  // different dimension, and as the warm starting point of the fallback. In the
  // mixture path this is the previous marginal, so an update starts where the
  // last one left off.
  const Point effectiveParameter(distribution_.getParameter());
  Point currentParameter;
  for (UnsignedInteger j = 0; j < effectiveParameterSize; ++ j)
  {
    if (!knownParameterIndices_.contains(j))
      currentParameter.add(effectiveParameter[j]);
  }

  // An optimum whose value is at the penalty floor is useless: the objective
  // returns exactly -LogMaxScalar when the parameter vector is not admissible.
  // The comparison with a margin of one unit is the test of the floor itself,
  // not of a converged value.
  const Scalar penaltyFloor = -SpecFunc::LogMaxScalar + 1.0;

  Point parameter;
  Bool usableOptimum = false;

  // The first attempt never swallows an exception: a solver which throws is a
  // configuration or a process failure and must propagate.
  OptimizationAlgorithm solver(solver_);
  if (solver.getStartingPoint().getDimension() != problem.getDimension())
  {
    LOGINFO(OSS() << "The given starting point=" << solver.getStartingPoint() << " has a dimension=" << solver.getStartingPoint().getDimension() << " which is different from the expected parameter dimension=" << problem.getDimension() << ". Switching to the default parameter value=" << effectiveParameter);

    solver.setStartingPoint(currentParameter);
  }
  solver.setProblem(problem);
  solver.run();

  parameter = solver.getResult().getOptimalPoint();
  Bool rejected = (parameter.getDimension() == 0);
  if (! rejected && fallbackAllowed)
    rejected = (! (problem.getObjective()(parameter)[0] > penaltyFloor));
  usableOptimum = ! rejected;

  if (rejected && fallbackAllowed)
  {
    // The gradient is analytic where the parameter vector is admissible, but it
    // is a zero matrix otherwise, so a solver which trusts it can stop on an
    // inadmissible point without noticing. The fallback is a second chance, not
    // a guarantee: the mixture factory configures Cobyla, or MultiStart based
    // on Cobyla, as the solver itself when the objective is hard.

    // A fresh problem for the fallback, so the evaluation counter of its
    // objective starts at zero and its budget is its own.
    const OptimizationProblem fallbackProblem(buildLogLikelihoodProblem(sample, distribution_, knownParameterValues_, knownParameterIndices_, normalizedWeights, optimizationBounds_, optimizationInequalityConstraint_));
    OptimizationAlgorithm fallback;
    Bool usedMultiStart = false;
    // A MultiStart of the configured solver needs a closed box to sample its
    // starting points in, and the configured solver must not be a MultiStart
    // itself, which forbids nesting.
    if (useMultiStart_ && multiStartNbPoints_ > 1
        && solver_.getImplementation()->getClassName() != "MultiStart"
        && optimizationBounds_.getDimension() == fallbackProblem.getDimension())
    {
      Sample startingPoints;
      if (buildMultiStartStartingPoints(optimizationBounds_, fallbackProblem.getDimension(), multiStartNbPoints_, currentParameter, startingPoints))
      {
        MultiStart multiStartSolver(solver_, startingPoints);
        // The local results are not used, and keeping one optimization result
        // per local search is costly when the fit is called from the mixture.
        multiStartSolver.setKeepResults(false);
        fallback = multiStartSolver;
        usedMultiStart = true;
      }
    }
    if (! usedMultiStart)
    {
      Cobyla cobyla;
      cobyla.setStartingPoint(currentParameter);
      // The budget of the fallback comes from the configured solver, so the
      // caller controls the cost of both attempts with a single setting. With
      // the MultiStart, its constructor sets its global budget to the number
      // of starting points times the budget of the local solver, so the
      // configured budget is the budget of one local search in both cases.
      cobyla.setMaximumCallsNumber(solver_.getMaximumCallsNumber());
      cobyla.setMaximumAbsoluteError(solver_.getMaximumAbsoluteError());
      cobyla.setMaximumConstraintError(solver_.getMaximumConstraintError());
      fallback = cobyla;
    }
    LOGWARN(OSS() << "The optimization of the log likelihood by " << solver.getImplementation()->getClassName() << " yielded an empty or fully penalized optimum, retrying with " << fallback.getImplementation()->getClassName() << " from " << (usedMultiStart ? "low discrepancy starting points in the optimization bounds" : "the current parameter as starting point"));
    try
    {
      fallback.setProblem(fallbackProblem);
      fallback.run();
      parameter = fallback.getResult().getOptimalPoint();
      usableOptimum = (parameter.getDimension() != 0 && fallbackProblem.getObjective()(parameter)[0] > penaltyFloor);
    }
    catch (const Exception & ex)
    {
      // The rescue itself failing is not a process failure: this is the last
      // attempt, and the reason of the failure is reported by the throw below.
      LOGWARN(OSS() << "The fallback optimization by " << fallback.getImplementation()->getClassName() << " failed with " << ex);
    }
  }

  if (! usableOptimum)
  {
    if (weighted)
      throw NotDefinedException(HERE) << "Error: the weighted optimization of MaximumLikelihoodFactory did not yield a usable optimum, even with the fallback";
    throw InvalidArgumentException(HERE) << "optimization in MaximumLikelihoodFactory did not yield feasible points";
  }

  Point result(effectiveParameterSize);
  // set unknown values
  UnsignedInteger index = 0;
  for (UnsignedInteger j = 0; j < effectiveParameterSize; ++ j)
  {
    if (!knownParameterIndices_.contains(j))
    {
      result[j] = parameter[index];
      ++ index;
    }
  }
  // set known values
  const UnsignedInteger knownParametersSize = knownParameterIndices_.getSize();
  for (UnsignedInteger j = 0; j < knownParametersSize; ++ j)
  {
    result[knownParameterIndices_[j]] = knownParameterValues_[j];
  }
  return result;
}

Point MaximumLikelihoodFactory::buildParameter(const Sample & sample) const
{
  // An empty weight vector selects the unweighted path, so the behavior of
  // this method is exactly the one of the previous version.
  return buildParameterImpl(sample, Point());
}

Point MaximumLikelihoodFactory::buildParameter(const Sample & sample, const Point & weights) const
{
  if (weights.getSize() != sample.getSize())
    throw InvalidArgumentException(HERE) << "Error: the weights size " << weights.getSize() << " must match the sample size " << sample.getSize();
  // Validate the weights: finite, nonnegative, with a strictly positive sum.
  // The negated form rejects nan as well as negative values, and the finiteness
  // test rejects infinity: an infinite weight would give nan weights after the
  // normalization, which is the failure mode of a check written as w >= 0 only.
  Scalar totalWeight = 0.0;
  for (UnsignedInteger i = 0; i < weights.getSize(); ++ i)
  {
    const Scalar weight = weights[i];
    if (! (weight >= 0.0) || ! std::isfinite(weight))
      throw InvalidArgumentException(HERE) << "Error: expected a finite nonnegative weight at index " << i << ", got " << weight;
    totalWeight += weight;
  }
  if (! std::isfinite(totalWeight) || ! (totalWeight > 0.0))
    throw InvalidArgumentException(HERE) << "Error: expected a finite strictly positive total weight, got " << totalWeight;
  // Normalize once, so the objective is the weighted mean of the log PDF and
  // has the same scale as the unweighted one.
  Point normalizedWeights(weights.getSize());
  for (UnsignedInteger i = 0; i < weights.getSize(); ++ i)
    normalizedWeights[i] = weights[i] / totalWeight;
  return buildParameterImpl(sample, normalizedWeights);
}


Distribution MaximumLikelihoodFactory::build(const Point & parameter) const
{
  if (parameter.getDimension() != distribution_.getParameterDimension())
    throw InvalidArgumentException(HERE) << "Error: expected parameter of size " << distribution_.getParameterDimension() << ", got size " << parameter.getSize();
  Distribution result(distribution_);
  // set known values
  Point parameter2(parameter);
  UnsignedInteger knownParametersSize = knownParameterIndices_.getSize();
  for (UnsignedInteger j = 0; j < knownParametersSize; ++ j)
  {
    parameter2[knownParameterIndices_[j]] = knownParameterValues_[j];
  }
  result.setParameter(parameter2);
  return result;
}


Distribution MaximumLikelihoodFactory::build() const
{
  return build(distribution_.getParameter());
}

Distribution MaximumLikelihoodFactory::build(const Sample & sample) const
{
  Distribution result(distribution_);
  result.setParameter(buildParameter(sample));
  result.setDescription(sample.getDescription());
  return result;
}

Distribution MaximumLikelihoodFactory::build(const Sample & sample, const Point & weights) const
{
  Distribution result(distribution_);
  result.setParameter(buildParameter(sample, weights));
  result.setDescription(sample.getDescription());
  return result;
}


/* Accessor to optimization bounds */
void MaximumLikelihoodFactory::setOptimizationBounds(const Interval & optimizationBounds)
{
  optimizationBounds_ = optimizationBounds;
}

Interval MaximumLikelihoodFactory::getOptimizationBounds() const
{
  return optimizationBounds_;
}

void MaximumLikelihoodFactory::setOptimizationInequalityConstraint(const Function & optimizationInequalityConstraint)
{
  optimizationInequalityConstraint_ = optimizationInequalityConstraint;
}

/* MultiStart fallback accessor */
void MaximumLikelihoodFactory::setUseMultiStart(const Bool useMultiStart)
{
  useMultiStart_ = useMultiStart;
}

Bool MaximumLikelihoodFactory::getUseMultiStart() const
{
  return useMultiStart_;
}

/* Number of starting points of the MultiStart fallback accessor */
void MaximumLikelihoodFactory::setMultiStartNbPoints(const UnsignedInteger multiStartNbPoints)
{
  // One starting point is the warm starting point alone, which is the first
  // attempt, so it is not a fallback. A user who wants no fallback disables it
  // with setUseMultiStart(false).
  if (! (multiStartNbPoints > 1))
    throw InvalidArgumentException(HERE) << "Error: expected a number of starting points strictly greater than 1 for the MultiStart fallback, got " << multiStartNbPoints;
  multiStartNbPoints_ = multiStartNbPoints;
}

UnsignedInteger MaximumLikelihoodFactory::getMultiStartNbPoints() const
{
  return multiStartNbPoints_;
}

void MaximumLikelihoodFactory::setOptimizationAlgorithm(const OptimizationAlgorithm& solver)
{
  solver_ = solver;
}

OptimizationAlgorithm MaximumLikelihoodFactory::getOptimizationAlgorithm() const
{
  return solver_;
}

/* Method save() stores the object through the StorageManager */
void MaximumLikelihoodFactory::save(Advocate & adv) const
{
  DistributionFactoryImplementation::save(adv);
  adv.saveAttribute("distribution_", distribution_);
  adv.saveAttribute("solver_", solver_);
  adv.saveAttribute("optimizationBounds_", optimizationBounds_);
  adv.saveAttribute("optimizationInequalityConstraint_", optimizationInequalityConstraint_);
  adv.saveAttribute("useMultiStart_", useMultiStart_);
  adv.saveAttribute("multiStartNbPoints_", multiStartNbPoints_);
}

/* Method load() reloads the object from the StorageManager */
void MaximumLikelihoodFactory::load(Advocate & adv)
{
  DistributionFactoryImplementation::load(adv);
  if (adv.hasAttribute("distribution_"))
    adv.loadAttribute("distribution_", distribution_);
  if (adv.hasAttribute("solver_"))
    adv.loadAttribute("solver_", solver_);
  adv.loadAttribute("optimizationBounds_", optimizationBounds_);
  adv.loadAttribute("optimizationInequalityConstraint_", optimizationInequalityConstraint_);
  // The fallback policy was not persisted in the previous versions, so its
  // attributes are optional, and the value read from the ResourceMap by the
  // constructor is kept when they are absent.
  if (adv.hasAttribute("useMultiStart_"))
    adv.loadAttribute("useMultiStart_", useMultiStart_);
  if (adv.hasAttribute("multiStartNbPoints_"))
    adv.loadAttribute("multiStartNbPoints_", multiStartNbPoints_);
}


Distribution MaximumLikelihoodFactory::BuildGaussianEstimator (
  const Distribution & distribution,
  const Sample & sample)
{
  const UnsignedInteger size = sample.getSize();
  const UnsignedInteger parameterDimension = distribution.getParameterDimension();
  Matrix theta(parameterDimension, parameterDimension);
  const Point dpdf(distribution.computeLogPDFGradient(sample).getImplementation()->getData());
  UnsignedInteger offset = 0;
  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    const Matrix dpdfi(parameterDimension, 1, dpdf.begin() + offset, dpdf.begin() + offset + parameterDimension);
    offset += parameterDimension;
    theta = theta + dpdfi.computeGram(false);
  }
  const CovarianceMatrix covariance(SymmetricMatrix(theta.getImplementation()).inverse().getImplementation());
  return Normal(distribution.getParameter(), covariance);
}


DistributionFactoryResult MaximumLikelihoodFactory::BuildEstimator (
  const DistributionFactoryImplementation & factory,
  const Sample & sample,
  const Bool isRegular)
{
  const Distribution distribution(factory.build(sample));
  Distribution parameterDistribution;
  if (isRegular)
    parameterDistribution = BuildGaussianEstimator(distribution, sample);
  else
  {
    const UnsignedInteger bootstrapSize = factory.getBootstrapSize();
    BootstrapExperiment experiment(sample);
    Sample parameterSample(0, distribution.getParameterDimension());
    for (UnsignedInteger i = 0; i < bootstrapSize; ++ i)
    {
      Sample bootstrapSample(experiment.generate());
      Distribution estimatedDistribution(factory.build(bootstrapSample));
      parameterSample.add(estimatedDistribution.getParameter());
    }
    KernelSmoothing ks;
    parameterDistribution = ks.build(parameterSample);
  }
  DistributionFactoryResult result(distribution, parameterDistribution);
  return result;
}

END_NAMESPACE_OPENTURNS
