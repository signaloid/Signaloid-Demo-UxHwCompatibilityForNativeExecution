/*
 *	Copyright (c) 2023–2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */
#ifndef UXHW_H
#define UXHW_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

/*
 *	Link to UxHw API documentation: https://docs.signaloid.io/docs/hardware-api/.
 */

#define SignaloidParticleModifier ""

/*
 *	The `uncertain` type modifier, its printf length modifier and the
 *	uncertain math functions. Native execution holds no distributions, so,
 *	as in the UxHw API without `ENABLE_UNCERTAIN_TYPE_MODIFIER`, `uncertain`
 *	is empty, `SignaloidUncertainModifier` prints a plain value, and each
 *	uncertain math function is its <math.h> counterpart.
 */
#define SignaloidUncertainModifier ""

#ifndef uncertain
#define uncertain
#endif

#include <math.h>

#define strtouf(x, y) strtof(x, y)
#define strtoud(x, y) strtod(x, y)

#define uacos(x) acos(x)
#define uacosf(x) acosf(x)

#define uacosh(x) acosh(x)
#define uacoshf(x) acoshf(x)

#define uasinf(x) asinf(x)
#define uasin(x) asin(x)

#define uasinhf(x) asinhf(x)
#define uasinh(x) asinh(x)

#define uatanf(x) atanf(x)
#define uatan(x) atan(x)

#define uatanhf(x) atanhf(x)
#define uatanh(x) atanh(x)

#define ucbrtf(x) cbrtf(x)
#define ucbrt(x) cbrt(x)

#define uceilf(x) ceilf(x)
#define uceil(x) ceil(x)

#define ucosf(x) cosf(x)
#define ucos(x) cos(x)

#define ucoshf(x) coshf(x)
#define ucosh(x) cosh(x)

#define uerff(x) erff(x)
#define uerf(x) erf(x)

#define uerfcf(x) erfcf(x)
#define uerfc(x) erfc(x)

#define uexpf(x) expf(x)
#define uexp(x) exp(x)

#define uexp2f(x) exp2f(x)
#define uexp2(x) exp2(x)

#define uexpm1f(x) expm1f(x)
#define uexpm1(x) expm1(x)

#define ufabsf(x) fabsf(x)
#define ufabs(x) fabs(x)

#define ufloorf(x) floorf(x)
#define ufloor(x) floor(x)

#define ugammaf(x) gammaf(x)
#define ugamma(x) gamma(x)

#define ulgammaf(x) lgammaf(x)
#define ulgamma(x) lgamma(x)

#define ulogf(x) logf(x)
#define ulog(x) log(x)

#define ulog10f(x) log10f(x)
#define ulog10(x) log10(x)

#define ulog1pf(x) log1pf(x)
#define ulog1p(x) log1p(x)

#define ulog2f(x) log2f(x)
#define ulog2(x) log2(x)

#define ulogbf(x) logbf(x)
#define ulogb(x) logb(x)

#define unearbyintf(x) nearbyintf(x)
#define unearbyint(x) nearbyint(x)

#define urintf(x) rintf(x)
#define urint(x) rint(x)

#define uroundf(x) roundf(x)
#define uround(x) round(x)

#define usinf(x) sinf(x)
#define usin(x) sin(x)

#define usinhf(x) sinhf(x)
#define usinh(x) sinh(x)

#define usqrtf(x) sqrtf(x)
#define usqrt(x) sqrt(x)

#define utanf(x) tanf(x)
#define utan(x) tan(x)

#define utanhf(x) tanhf(x)
#define utanh(x) tanh(x)

#define utgammaf(x) tgammaf(x)
#define utgamma(x) tgamma(x)

#define utruncf(x) truncf(x)
#define utrunc(x) trunc(x)

#define uatan2f(x, y) atan2f(x,y)
#define uatan2(x, y) atan2(x, y)

#define ufmaxf(x, y) fmaxf(x, y)
#define ufmax(x, y) fmax(x, y)

#define ufminf(x, y) fminf(x, y)
#define ufmin(x, y) fmin(x, y)

#define upowf(x, y) powf(x, y)
#define upow(x, y) pow(x, y)

/*
 *	Data structures for specifying a weighted sample
 */
typedef struct
{
	float   sample;
	float   sampleWeight;
} WeightedFloatSample;

typedef struct
{
	double  sample;
	double  sampleWeight;
} WeightedDoubleSample;

#ifdef __cplusplus
extern "C"
{
#endif

double
UxHwDoubleSample(double value);

float
UxHwFloatSample(float value);

void
UxHwDoubleSampleBatch(double value, double *  destSampleArray, size_t numberOfRandomSamples);

void
UxHwFloatSampleBatch(float value, float *  destSampleArray, size_t numberOfRandomSamples);

double
UxHwDoubleDistFromSamples(double * samples, size_t sampleCount);

float
UxHwFloatDistFromSamples(float * samples, size_t sampleCount);

double
UxHwDoubleDistFromWeightedSamples(WeightedDoubleSample * samples, size_t weightedSampleCount);

float
UxHwFloatDistFromWeightedSamples(WeightedFloatSample * samples, size_t weightedSampleCount);

void
UxHwDoubleDistFromMultidimensionalSamples(double * destinationArray, void *  samples, size_t sampleCount, size_t sampleCardinality);

void
UxHwFloatDistFromMultidimensionalSamples(float * destinationArray, void *  samples, size_t sampleCount, size_t sampleCardinality);

double
UxHwDoubleExponentialDist(double mu);

float
UxHwFloatExponentialDist(float mu);

double
UxHwDoubleUniformDist(double a, double b);

float
UxHwFloatUniformDist(float a, float b);

double
UxHwDoubleGaussDist(double mu, double sigma);

float
UxHwFloatGaussDist(float mu, float sigma);

double
UxHwDoubleGumbel1Dist(double mu, double beta);

float
UxHwFloatGumbel1Dist(float mu, float beta);

double
UxHwDoubleLogisticDist(double location, double scale);

float
UxHwFloatLogisticDist(float location, float scale);

double
UxHwDoubleLaplaceDist(double mu, double b);

float
UxHwFloatLaplaceDist(float mu, float b);

double
UxHwDoubleWeibullDist(double k, double lambda);

float
UxHwFloatWeibullDist(float k, float lambda);

double
UxHwDoubleLognormalDist(double mu, double sigma);

float
UxHwFloatLognormalDist(float mu, float sigma);

double
UxHwDoubleBoundedparetoDist(double alpha, double xMin, double xMax);

float
UxHwFloatBoundedparetoDist(float alpha, float xMin, float xMax);

double
UxHwDoubleBetaDist(double a, double b);

float
UxHwFloatBetaDist(float a, float b);

double
UxHwDoubleGammaDist(double k, double theta);

float
UxHwFloatGammaDist(float k, float theta);

double
UxHwDoubleInverseGammaDist(double alpha, double beta);

float
UxHwFloatInverseGammaDist(float alpha, float beta);

double
UxHwDoubleChiSquaredDist(double k);

float
UxHwFloatChiSquaredDist(float k);

double
UxHwDoubleFDist(double d1, double d2);

float
UxHwFloatFDist(float d1, float d2);

double
UxHwDoubleStudentsTDist(double nu);

float
UxHwFloatStudentsTDist(float nu);

double
UxHwDoubleGEVDist(double xi);

float
UxHwFloatGEVDist(float xi);

double
UxHwDoubleMixture(double a, double b, double aScale);

float
UxHwFloatMixture(float a, float b, float aScale);

double
UxHwDoubleNthMoment(double value, size_t n);

float
UxHwFloatNthMoment(float value, size_t n);

double
UxHwDoubleNthMode(double value, size_t n);

float
UxHwFloatNthMode(float value, size_t n);

double
UxHwDoubleSupportMin(double value);

float
UxHwFloatSupportMin(float value);

double
UxHwDoubleSupportMax(double value);

float
UxHwFloatSupportMax(float value);

double
UxHwDoubleProbabilityGT(double value, double cutoff);

float
UxHwFloatProbabilityGT(float value, float cutoff);

double
UxHwDoubleGetIndependentCopy(double value);

float
UxHwFloatGetIndependentCopy(float value);

void
UxHwDoubleGetIndependentJointMultidimensionalCopy(double * srcDistArray, double *  destDistArray, size_t numberOfDistributions);

void
UxHwFloatGetIndependentJointMultidimensionalCopy(float * srcDistArray, float *  destDistArray, size_t numberOfDistributions);

double
UxHwDoubleLimitDistributionSupport(double value, double supportMin, double supportMax);

float
UxHwFloatLimitDistributionSupport(float value, float supportMin, float supportMax);

double
UxHwDoubleQuantile(double value, double probability);

float
UxHwFloatQuantile(float value, float probability);

double
UxHwDoubleEvaluatePDF(double value, double domainValue);

float
UxHwFloatEvaluatePDF(float value, float domainValue);

double
UxHwDoubleBayesLaplace(double ( * statisticalModel )(void *, double), void * modelParams, double prior, double observedData, size_t numberOfObservations);

float
UxHwFloatBayesLaplace(float ( * statisticalModel )(void *, float), void * modelParams, float prior, float observedData, size_t numberOfObservations);

/*
 *	The partial derivative of `value`, `orders[i]` times with respect to `variables[i]` (distributions
 *	created directly, not computed), as a distribution: same atoms and masses, each position replaced by
 *	that atom's derivative. NaN when unavailable, e.g. when `value` was already read (printed, mean taken) before this call.
 */
double
UxHwDoubleDerivative(double value, double *  variables, const uint8_t *  orders, size_t numberOfVariables);

float
UxHwFloatDerivative(float value, float *  variables, const uint8_t *  orders, size_t numberOfVariables);

double
UxHwDoubleArgmin(double functionOutput, double *  argumentArray, size_t numberOfArguments, double *  minimizingArgumentInstanceArray);

float
UxHwFloatArgmin(float functionOutput, float *  argumentArray, size_t numberOfArguments, float *  minimizingArgumentInstanceArray);

double
UxHwDoubleArgminTotallyCorrelatedInputs(double functionOutput, double *  argumentArray, size_t numberOfArguments, double *  minimizingArgumentInstanceArray);

float
UxHwFloatArgminTotallyCorrelatedInputs(float functionOutput, float *  argumentArray, size_t numberOfArguments, float *  minimizingArgumentInstanceArray);

#ifdef __cplusplus
}
#endif

#ifndef min
 #define min(a, b) ((a) < (b) ? (a) : (b))
#endif

#ifndef max
 #define max(a, b) ((a) > (b) ? (a) : (b))
#endif

#ifdef __cplusplus
extern "C"
#endif

void
UxHwFloatGeneratePath(
	void * parameterStructArray[],
	size_t numberOfParameterStructs,
	size_t pathLength,
	size_t numberOfStateVariables,
	void (* stateGeneratorFuncPtr)(void * parameterStruct, float * *  paths, size_t iterationStepCount, size_t numberOfStateVariables),
	float * * *   resultArray);

#ifdef __cplusplus
extern "C"
#endif

void
UxHwDoubleGeneratePath(
	void * parameterStructArray[],
	size_t numberOfParameterStructs,
	size_t pathLength,
	size_t numberOfStateVariables,
	void (* stateGeneratorFuncPtr)(void * parameterStruct, double * *  paths, size_t iterationStepCount, size_t numberOfStateVariables),
	double * * *  resultArray);

#ifdef __cplusplus
extern "C"
#endif

void
UxHwFloatGenerateConvergingPath(
	void * parameterStructArray[],
	size_t numberOfParameterStructs,
	size_t maxPathLength,
	size_t numberOfStateVariables,
	bool (* stateGeneratorFuncPtr)(void * parameterStruct, float * *  paths, size_t iterationStepCount, size_t numberOfStateVariables),
	float * *    resultArray);

#ifdef __cplusplus
extern "C"
#endif

void
UxHwDoubleGenerateConvergingPath(
	void * parameterStructArray[],
	size_t numberOfParameterStructs,
	size_t maxPathLength,
	size_t numberOfStateVariables,
	bool (* stateGeneratorFuncPtr)(void * parameterStruct, double * *  paths, size_t iterationStepCount, size_t numberOfStateVariables),
	double * *   resultArray);

#ifdef __cplusplus
extern "C"
#endif

void
UxHwFloatPropagateFunction(
	void ( * functionPtr )(void * args, float * input, size_t sizeOfInput, float * output, size_t sizeOfOutput),
	void *      args,
	float *     input,
	size_t sizeOfInput,
	float *     output,
	size_t sizeOfOutput);

#ifdef __cplusplus
extern "C"
#endif

void
UxHwDoublePropagateFunction(
	void ( * functionPtr )(void * args, double * input, size_t sizeOfInput, double * output, size_t sizeOfOutput),
	void *      args,
	double *    input,
	size_t sizeOfInput,
	double *    output,
	size_t sizeOfOutput);

#endif /* UXHW_H */
