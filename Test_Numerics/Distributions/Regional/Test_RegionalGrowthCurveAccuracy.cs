using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Distributions;
using Numerics.Distributions.Regional;

namespace Distributions.Regional
{
    /// <summary>
    /// The accuracy simulation of a regional growth curve against the R package lmomRFA.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Oracle: R 4.4.3, lmom 3.3 and lmomRFA 3.8, regsimq with nrep = 100,000 after set.seed(1), index = 1,
    /// f = (0.1, 0.5, 0.9, 0.99, 0.999), boundprob = (0.05, 0.95) and record lengths (20, 35, 50, 28, 60, 45, 33). The
    /// bias is the mean of sim.rgc / true.asgc less 1. regsimq has no t copula; those values come from the same steps
    /// written with rnorm, rchisq, pt, samlmu and pelgev, also with 100,000 regions.
    /// </para>
    /// <para>
    /// The random number streams differ, so the values are compared within Monte Carlo tolerance: about five standard
    /// errors for 20,000 realizations here.
    /// </para>
    /// </remarks>
    [TestClass]
    public class Test_RegionalGrowthCurveAccuracy
    {
        private static readonly int[] N = [20, 35, 50, 28, 60, 45, 33];
        private static readonly double[] F = [0.1, 0.5, 0.9, 0.99, 0.999];

        /// <summary>Returns the GEV with mean 1, L-CV 0.3 and L-skewness 0.25.</summary>
        private static UnivariateDistributionBase Gev() =>
            new RegionalGrowthCurve(UnivariateDistributionType.GeneralizedExtremeValue, 0.3, 0.25).GetDistribution();

        /// <summary>Returns the matrix with one correlation between every two of the seven sites.</summary>
        /// <param name="rho">The correlation.</param>
        private static double[,] Equicorrelation(double rho)
        {
            var matrix = new double[N.Length, N.Length];
            for (int i = 0; i < N.Length; i++)
                for (int j = 0; j < N.Length; j++) matrix[i, j] = i == j ? 1d : rho;
            return matrix;
        }

        /// <summary>Compares a simulation with reference values.</summary>
        /// <param name="accuracy">The simulation.</param>
        /// <param name="bias">The reference relative bias.</param>
        /// <param name="rmse">The reference relative RMSE.</param>
        /// <param name="lower">The reference 5% quantile of the ratio.</param>
        /// <param name="upper">The reference 95% quantile of the ratio.</param>
        private static void Check(RegionalGrowthCurveAccuracy accuracy, double[] bias, double[] rmse, double[] lower, double[] upper)
        {
            Assert.AreEqual(0, accuracy.FailedRealizations);
            for (int k = 0; k < F.Length; k++)
            {
                Assert.AreEqual(bias[k], accuracy.RelativeBias[k], 0.04 * rmse[k], $"bias at {F[k]}");
                Assert.AreEqual(rmse[k], accuracy.RelativeRMSE[k], 0.03 * rmse[k], $"RMSE at {F[k]}");
                Assert.AreEqual(lower[k], accuracy.LowerRatios[k], 0.08 * rmse[k], $"lower ratio at {F[k]}");
                Assert.AreEqual(upper[k], accuracy.UpperRatios[k], 0.08 * rmse[k], $"upper ratio at {F[k]}");
                Assert.AreEqual(accuracy.GrowthFactors[k] / accuracy.UpperRatios[k], accuracy.LowerBounds[k], 0d);
                Assert.AreEqual(accuracy.GrowthFactors[k] / accuracy.LowerRatios[k], accuracy.UpperBounds[k], 0d);
            }
        }

        /// <summary>Independent sites match lmomRFA.</summary>
        [TestMethod]
        public void IndependentSites_MatchLmomRFA()
        {
            Check(new RegionalGrowthCurveAccuracy(Gev(), UnivariateDistributionType.GeneralizedExtremeValue, N, F, realizations: 20000),
                [-0.00395830, 0.00554536, -0.00160128, -0.01437665, -0.02399990],
                [0.0505749, 0.0235916, 0.0177818, 0.0749603, 0.1442813],
                [0.913319, 0.966705, 0.969219, 0.871340, 0.768502],
                [1.07933, 1.04222, 1.02749, 1.11358, 1.23241]);
        }

        /// <summary>Sites joined by a Gaussian copula match lmomRFA.</summary>
        [TestMethod]
        public void CorrelatedSites_MatchLmomRFA()
        {
            Check(new RegionalGrowthCurveAccuracy(Gev(), UnivariateDistributionType.GeneralizedExtremeValue, N, F, Equicorrelation(0.6), realizations: 20000),
                [-0.00302753, 0.00482288, -0.00245387, -0.01030667, -0.00831533],
                [0.0810321, 0.0337995, 0.0283277, 0.1112806, 0.2195954],
                [0.861238, 0.945661, 0.951666, 0.831682, 0.711875],
                [1.12820, 1.05465, 1.04478, 1.18935, 1.39876]);
        }

        /// <summary>A fitted distribution other than the parent matches lmomRFA, including the bias of the wrong choice.</summary>
        [TestMethod]
        public void DifferentParent_MatchesLmomRFA()
        {
            var kappa = new RegionalGrowthCurve(UnivariateDistributionType.KappaFour, 0.25, 0.2, 0.18).GetDistribution();
            Check(new RegionalGrowthCurveAccuracy(kappa, UnivariateDistributionType.GeneralizedExtremeValue, N, F, Equicorrelation(0.3), realizations: 20000),
                [-0.008825572, 0.000977915, 0.007587711, -0.030927497, -0.088637498],
                [0.0499689, 0.0194288, 0.0226013, 0.0786738, 0.1559928],
                [0.908738, 0.967759, 0.973187, 0.859954, 0.730026],
                [1.07065, 1.03142, 1.04325, 1.09585, 1.14404]);
        }

        /// <summary>Sites joined by a t copula with 3 degrees of freedom match the R simulation.</summary>
        [TestMethod]
        public void StudentTCopula_MatchesR()
        {
            var accuracy = new RegionalGrowthCurveAccuracy(Gev(), UnivariateDistributionType.GeneralizedExtremeValue, N, F, Equicorrelation(0.6), 3d, realizations: 20000);
            Assert.AreEqual(3d, accuracy.DegreesOfFreedom);
            Check(accuracy,
                [-0.00132280, 0.00503666, -0.00389226, -0.00921936, 0.00252736],
                [0.0913360, 0.0411399, 0.0321531, 0.1359107, 0.2839461],
                [0.846788, 0.932085, 0.943976, 0.807013, 0.673504],
                [1.14754, 1.06373, 1.04916, 1.23876, 1.52347]);
        }

        /// <summary>The results depend on the seed only, not on the number of threads.</summary>
        [TestMethod]
        public void DeterministicAcrossThreadCounts()
        {
            RegionalGrowthCurveAccuracy Run(int threads, int seed) => new(Gev(), UnivariateDistributionType.GeneralizedNormal,
                N, F, Equicorrelation(0.5), 5d, realizations: 200, seed: seed, maxDegreeOfParallelism: threads);
            var one = Run(1, 7);
            foreach (int threads in new[] { 2, 8, -1 })
            {
                var other = Run(threads, 7);
                CollectionAssert.AreEqual(one.RelativeRMSE, other.RelativeRMSE);
                CollectionAssert.AreEqual(one.LowerBounds, other.LowerBounds);
                CollectionAssert.AreEqual(one.SimulatedParameters(), other.SimulatedParameters());
                CollectionAssert.AreEqual(one.SimulatedSiteMeans(), other.SimulatedSiteMeans());
            }
            CollectionAssert.AreNotEqual(one.RelativeRMSE, Run(1, 8).RelativeRMSE);
        }

        /// <summary>
        /// Record lengths are the years from the first; site means and the scale of the parent move the simulated site
        /// means only; and each row of parameters is the growth curve of its realization.
        /// </summary>
        [TestMethod]
        public void RecordYearsMeansAndRows()
        {
            var years = new bool[N.Length, 60];
            for (int i = 0; i < N.Length; i++)
                for (int j = 0; j < N[i]; j++) years[i, j] = true;
            double[] means = [12d, 30d, 8d, 55d, 20d, 41d, 17d];
            var gev = Gev();
            var plain = new RegionalGrowthCurveAccuracy(gev, UnivariateDistributionType.GeneralizedExtremeValue, N, F, Equicorrelation(0.6), realizations: 500);
            var scaled = new RegionalGrowthCurveAccuracy(gev, UnivariateDistributionType.GeneralizedExtremeValue, years, F, Equicorrelation(0.6), siteMeans: means, realizations: 500);
            double[,] plainMeans = plain.SimulatedSiteMeans(), scaledMeans = scaled.SimulatedSiteMeans(), parameters = plain.SimulatedParameters();
            Assert.AreEqual(500, parameters.GetLength(0));
            for (int k = 0; k < F.Length; k++) Assert.AreEqual(plain.RelativeRMSE[k], scaled.RelativeRMSE[k], 1E-12);
            for (int i = 0; i < N.Length; i++)
            {
                double average = 0d;
                for (int r = 0; r < 500; r++)
                {
                    Assert.AreEqual(means[i] * plainMeans[r, i], scaledMeans[r, i], 1E-12 * means[i]);
                    average += plainMeans[r, i] / 500d;
                }
                Assert.AreEqual(1d, average, 0.05);
            }
            double bias = 0d;
            for (int r = 0; r < 500; r++)
                bias += (new GeneralizedExtremeValue(parameters[r, 0], parameters[r, 1], parameters[r, 2]).InverseCDF(0.99) / gev.InverseCDF(0.99) - 1d) / 500d;
            Assert.AreEqual(plain.RelativeBias[3], bias, 1E-12);

            // A parent in other units has the same growth curve.
            var tens = new GeneralizedExtremeValue(gev.GetParameters[0] * 10d, gev.GetParameters[1] * 10d, gev.GetParameters[2]);
            var other = new RegionalGrowthCurveAccuracy(tens, UnivariateDistributionType.GeneralizedExtremeValue, N, F, Equicorrelation(0.6), realizations: 500);
            for (int k = 0; k < F.Length; k++) Assert.AreEqual(plain.RelativeRMSE[k], other.RelativeRMSE[k], 1E-10);
        }

        /// <summary>Correlated sites give less information than independent ones, and one site less than seven.</summary>
        [TestMethod]
        public void CorrelationAndFewerSitesWidenTheBounds()
        {
            double Rmse(int[] n, double[,] correlation) => new RegionalGrowthCurveAccuracy(Gev(), UnivariateDistributionType.GeneralizedExtremeValue, n, [0.99], correlation).RelativeRMSE[0];
            double independent = Rmse(N, null), correlated = Rmse(N, Equicorrelation(0.8)), single = Rmse([35], null);
            Assert.IsLessThan(correlated, independent);
            Assert.IsLessThan(single, correlated);
        }

        /// <summary>
        /// Regions that cannot be fitted are counted, and a growth factor that is not positive has no relative accuracy.
        /// </summary>
        [TestMethod]
        public void FailuresAndNonpositiveGrowthFactors()
        {
            // Four values from a normal parent with a large L-CV often have a mean or ratios that no fit accepts.
            var accuracy = new RegionalGrowthCurveAccuracy(new Normal(1d, 1d), UnivariateDistributionType.PearsonTypeIII, [4, 4], [0.01, 0.9], realizations: 400);
            Assert.IsGreaterThan(0, accuracy.FailedRealizations);
            Assert.IsLessThan(400, accuracy.FailedRealizations);
            Assert.AreEqual(400 - accuracy.FailedRealizations, accuracy.SimulatedParameters().GetLength(0));
            Assert.AreEqual(400 - accuracy.FailedRealizations, accuracy.SimulatedSiteMeans().GetLength(0));
            Assert.IsLessThan(0d, accuracy.GrowthFactors[0]);
            foreach (var values in new[] { accuracy.RelativeBias, accuracy.RelativeRMSE, accuracy.LowerRatios, accuracy.UpperRatios, accuracy.LowerBounds, accuracy.UpperBounds })
            {
                Assert.IsTrue(double.IsNaN(values[0]));
                Assert.IsFalse(double.IsNaN(values[1]));
            }
        }

        /// <summary>Invalid arguments are refused.</summary>
        [TestMethod]
        public void InvalidInputs()
        {
            var gev = Gev();
            const UnivariateDistributionType type = UnivariateDistributionType.GeneralizedExtremeValue;
            int[] two = [10, 10];
            Assert.ThrowsExactly<ArgumentNullException>(() => new RegionalGrowthCurveAccuracy(null, type, two, F));
            Assert.ThrowsExactly<ArgumentNullException>(() => new RegionalGrowthCurveAccuracy(gev, type, (int[])null, F));
            Assert.ThrowsExactly<ArgumentNullException>(() => new RegionalGrowthCurveAccuracy(gev, type, (bool[,])null, F));
            Assert.ThrowsExactly<ArgumentNullException>(() => new RegionalGrowthCurveAccuracy(gev, type, two, null));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => new RegionalGrowthCurveAccuracy(gev, UnivariateDistributionType.Normal, two, F));
            Assert.ThrowsExactly<ArgumentException>(() => new RegionalGrowthCurveAccuracy(new Normal(0d, 1d), type, two, F));
            Assert.ThrowsExactly<ArgumentException>(() => new RegionalGrowthCurveAccuracy(new Normal(1d, double.NaN), type, two, F));
            Assert.ThrowsExactly<ArgumentException>(() => new RegionalGrowthCurveAccuracy(gev, type, Array.Empty<int>(), F));
            Assert.ThrowsExactly<ArgumentException>(() => new RegionalGrowthCurveAccuracy(gev, type, [10, 3], F));
            Assert.ThrowsExactly<ArgumentException>(() => new RegionalGrowthCurveAccuracy(gev, type, new bool[2, 10], F));
            Assert.ThrowsExactly<ArgumentException>(() => new RegionalGrowthCurveAccuracy(gev, type, two, Array.Empty<double>()));
            foreach (double p in new[] { 0d, 1d, double.NaN })
                Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => new RegionalGrowthCurveAccuracy(gev, type, two, [p]));
            foreach (var matrix in new[]
            {
                new double[3, 3], new[,] { { 1d, 1d }, { 1d, 1d } }, new[,] { { 1d, 0.5 }, { 0.4, 1d } },
                new[,] { { 2d, 0.5 }, { 0.5, 1d } }, new[,] { { 1d, double.NaN }, { double.NaN, 1d } }
            })
                Assert.ThrowsExactly<ArgumentException>(() => new RegionalGrowthCurveAccuracy(gev, type, two, F, matrix));
            foreach (double freedom in new[] { 0.5, double.NaN, double.NegativeInfinity })
                Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => new RegionalGrowthCurveAccuracy(gev, type, two, F, degreesOfFreedom: freedom));
            Assert.ThrowsExactly<ArgumentException>(() => new RegionalGrowthCurveAccuracy(gev, type, two, F, siteMeans: [1d]));
            Assert.ThrowsExactly<ArgumentException>(() => new RegionalGrowthCurveAccuracy(gev, type, two, F, siteMeans: [1d, 0d]));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => new RegionalGrowthCurveAccuracy(gev, type, two, F, level: 1d));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => new RegionalGrowthCurveAccuracy(gev, type, two, F, realizations: 1));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => new RegionalGrowthCurveAccuracy(gev, type, two, F, maxDegreeOfParallelism: 0));
        }

        /// <summary>
        /// A ratio of the estimated to the true growth factor that is not positive bounds nothing, so both error bounds are
        /// infinite there, as in regquantbounds of lmomRFA.
        /// </summary>
        [TestMethod]
        public void Bounds_AreInfiniteForRatiosThatAreNotPositive()
        {
            var accuracy = new RegionalGrowthCurveAccuracy(new Exponential(0d, 1d), UnivariateDistributionType.GeneralizedExtremeValue,
                new[] { 60, 60, 60 }, new[] { 0.01, 0.9 });
            Assert.IsLessThan(0d, accuracy.UpperRatios[0]);
            Assert.AreEqual(double.PositiveInfinity, accuracy.LowerBounds[0]);
            Assert.AreEqual(double.PositiveInfinity, accuracy.UpperBounds[0]);
            Assert.AreEqual(accuracy.GrowthFactors[1] / accuracy.UpperRatios[1], accuracy.LowerBounds[1], 0d);
            Assert.AreEqual(accuracy.GrowthFactors[1] / accuracy.LowerRatios[1], accuracy.UpperBounds[1], 0d);
        }
    }
}
