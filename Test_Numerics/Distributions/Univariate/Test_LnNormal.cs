using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Distributions;

namespace Distributions.Univariate
{
    /// <summary>
    /// Testing the Ln-Normal (Galton) distribution algorithm.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     <list type="bullet">
    ///     <item> Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil </item>
    ///     <item> Tiki Gonzalez, USACE Risk Management Center, julian.t.gonzalez@usace.army.mil</item>
    ///     </list>
    /// </para>
    /// <para>
    /// <b> References: </b>
    /// </para>
    /// <para>
    /// <see href = "https://github.com/mathnet/mathnet-numerics/blob/master/src/Numerics.Tests/DistributionTests" />
    /// </para>
    /// </remarks>
    [TestClass]
    public class Test_LnNormal
    {

        // Reference: "Flood Frequency Analysis", A.R. Rao & K.H. Hamed, CRC Press, 2000.
        // Table 1.8.1 Wabash River at Lafayette, IN
        private double[] sample = new double[] { 41500d, 57000d, 44000d, 49000d, 31000d, 45900d, 19000d, 41100d, 37300d, 76000d, 33200d, 61200d, 76000d, 59800d, 44400d, 58400d, 53600d, 59800d, 63300d, 57700d, 64000d, 63500d, 38000d, 74600d, 13100d, 37600d, 67500d, 21700d, 37000d, 93500d, 58500d, 63300d, 74400d, 34200d, 14600d, 44200d, 13100d, 73300d, 46600d, 39400d, 41200d, 41300d, 62000d, 90000d, 50600d, 41900d, 35000d, 16500d, 35300d, 30000d, 52600d, 99000d, 89000d, 39500d, 55400d, 46000d, 63000d, 58300d, 36500d, 14600d, 64900d, 68500d, 69100d, 42600d, 31000d, 39400d, 40700d, 53400d, 36000d, 43900d, 23600d, 50500d, 49700d, 48100d, 44500d, 56400d, 60800d, 40400d, 80400d, 41600d, 14700d, 33300d, 40700d, 53300d, 77400d };

        /// <summary>
        /// Verification of Ln-Normal Distribution fit with method of moments.
        /// </summary>
        /// <remarks>
        /// <para>
        /// Reference: "Flood Frequency Analysis", A.R. Rao &amp; K.H. Hamed, CRC Press, 2000.
        /// </para>
        /// <para>
        /// Example 5.2.1 page 99.
        /// </para>
        /// </remarks>
        [TestMethod()]
        public void Test_LnNormal_MOM_Fit()
        {

            var LN = new LnNormal();
            LN.Estimate(sample, ParameterEstimationMethod.MethodOfMoments);
            double u1 = LN.Mu;
            double u2 = LN.Sigma;
            double true_u1 = 10.7676d;
            double true_u2 = 0.4544d;
            Assert.IsLessThan(0.01d, (u1 - true_u1) / true_u1 );
            Assert.IsLessThan( 0.01d, (u2 - true_u2) / true_u2 );
        }

        /// <summary>
        /// Verification of Ln-Normal Distribution fit with method of maximum likelihood.
        /// </summary>
        /// <remarks>
        /// <para>
        /// Reference: "Flood Frequency Analysis", A.R. Rao &amp; K.H. Hamed, CRC Press, 2000.
        /// </para>
        /// <para>
        /// Example 5.2.1 page 99.
        /// </para>
        /// </remarks>
        [TestMethod()]
        public void Test_LnNormal_MLE_Fit()
        {
            var LN = new LnNormal();
            LN.Estimate(sample, ParameterEstimationMethod.MaximumLikelihood);
            double u1 = LN.Mu;
            double u2 = LN.Sigma;
            double true_u1 = 10.7711d;
            double true_u2 = 0.4562d;
            Assert.IsLessThan(0.01d, (u1 - true_u1) / true_u1);
            Assert.IsLessThan(0.01d, (u2 - true_u2) / true_u2);
        }

        /// <summary>
        /// Test the quantile function for the Ln-Normal Distribution.
        /// </summary>
        /// <remarks>
        /// <para>
        /// Reference: "Flood Frequency Analysis", A.R. Rao &amp; K.H. Hamed, CRC Press, 2000.
        /// </para>
        /// <para>
        /// Example 5.2.2 page 102.
        /// </para>
        /// </remarks>
        [TestMethod()]
        public void Test_LnNormal_Quantile()
        {
            var LN = new LnNormal() { Mu = 10.7676d, Sigma = 0.4544d };
            double q100 = LN.InverseCDF(0.99d);
            double true_q100 = 136611d;
            Assert.IsLessThan(0.01d, (q100 - true_q100) / true_q100);
            double p = LN.CDF(q100);
            double true_p = 0.99d;
            Assert.IsLessThan(0.01d, (p - true_p) / true_p);
        }

        /// <summary>
        /// Test the standard error for the Ln-Normal Distribution.
        /// </summary>
        /// <remarks>
        /// <para>
        /// Reference: "Flood Frequency Analysis", A.R. Rao &amp; K.H. Hamed, CRC Press, 2000.
        /// </para>
        /// <para>
        /// Example 5.1.3 page 94.
        /// </para>
        /// </remarks>
        [TestMethod()]
        public void Test_LnNormal_StandardError()
        {
            // Maximum Likelihood
            var LN = new LnNormal() { Mu = 10.7711d, Sigma = 0.4562d };
            LN.Estimate(sample, ParameterEstimationMethod.MaximumLikelihood);
            double qVar99 = Math.Sqrt(LN.QuantileVariance(0.99d, 85, ParameterEstimationMethod.MaximumLikelihood));
            double true_qVar99 = 13113d;
            Assert.IsLessThan(0.01d, (qVar99 - true_qVar99) / true_qVar99);
        }

        /// <summary>
        /// Test the conditional expectation using textbook solution.
        /// </summary>
        [TestMethod()]
        public void Test_ConditionalExpectation()
        {
            double mu = 10d;
            double sigma = 5d;
            double alpha = 0.999;
            var LN = new LnNormal(mu, sigma);

            double CE = LN.ConditionalExpectedValue(alpha);
            double true_CE = Math.Exp(LN.Mu + 0.5 * LN.Sigma * LN.Sigma) / (1d - alpha) * (1 - Normal.StandardCDF(Normal.StandardZ(alpha) - LN.Sigma));
            Assert.AreEqual(true_CE, CE, 1E-4);

        }

        /// <summary>
        /// Verifying that inputs can create an Ln Normal distribution.
        /// </summary>
        [TestMethod()]
        public void Test_Construction()
        {
            var LN = new LnNormal();
            Assert.AreEqual(10, LN.Mean,  1E-4);
            Assert.AreEqual(10, LN.StandardDeviation,  1E-4);

            var LN2 = new LnNormal(1, 1);
            Assert.AreEqual(1, LN2.Mean, 1E-4);
            Assert.AreEqual(1, LN2.StandardDeviation, 1E-4);
        }

        /// <summary>
        /// Testing distribution with bad parameters.
        /// </summary>
        [TestMethod()]
        public void Test_InvalidParameters()
        {
            var LN = new LnNormal(double.NaN, 0);
            Assert.IsFalse(LN.ParametersValid);

            var LN2 = new LnNormal(double.PositiveInfinity, 1);
            Assert.IsFalse(LN2.ParametersValid);

            var LN3 = new LnNormal(0,double.PositiveInfinity);
            Assert.IsFalse(LN3.ParametersValid);
        }

        /// <summary>
        /// Parameters that are not valid are kept as they were given, as by every other distribution, so a caller can
        /// show them, correct one of them, and store them.
        /// </summary>
        /// <param name="mean">The mean.</param>
        /// <param name="standardDeviation">The standard deviation.</param>
        [TestMethod()]
        [DataRow(120d, -1d)]
        [DataRow(120d, 0d)]
        [DataRow(-5d, 8d)]
        [DataRow(0d, 8d)]
        [DataRow(-5d, -1d)]
        [DataRow(120d, double.NaN)]
        [DataRow(double.NaN, 8d)]
        [DataRow(double.PositiveInfinity, 8d)]
        [DataRow(120d, double.PositiveInfinity)]
        public void Test_InvalidParameters_AreKeptAsGiven(double mean, double standardDeviation)
        {
            var LN = new LnNormal(120, 8);
            LN.SetParameters(new[] { mean, standardDeviation });

            // The values are kept, reported as invalid, and not usable
            Assert.IsFalse(LN.ParametersValid);
            CollectionAssert.AreEqual(new[] { mean, standardDeviation }, LN.GetParameters);
            Assert.AreEqual(mean, LN.Mean);
            Assert.AreEqual(standardDeviation, LN.StandardDeviation);
            Assert.IsTrue(double.IsNaN(LN.Mu));
            Assert.IsTrue(double.IsNaN(LN.Sigma));
            Assert.IsNotNull(LN.ValidateParameters(LN.GetParameters, false));
            Assert.Throws<ArgumentOutOfRangeException>(() => LN.CDF(100));
            Assert.Throws<ArgumentOutOfRangeException>(() => LN.InverseCDF(0.5));

            // A copy and a stored distribution keep them too
            CollectionAssert.AreEqual(LN.GetParameters, LN.Clone().GetParameters);
            Assert.IsFalse(LN.Clone().ParametersValid);
            var restored = UnivariateDistributionFactory.CreateDistribution(LN.ToXElement());
            CollectionAssert.AreEqual(LN.GetParameters, restored.GetParameters);
            Assert.IsFalse(restored.ParametersValid);
            Assert.AreEqual(LN.ToXElement().ToString(), restored.ToXElement().ToString());
        }

        /// <summary>
        /// Correcting the one value that is not valid gives the distribution those two values define.
        /// </summary>
        [TestMethod()]
        public void Test_InvalidParameters_CorrectingOneValueRestoresTheDistribution()
        {
            var LN = new LnNormal(120, 8);
            LN.SetParameters(new[] { LN.Mean, -1d });
            LN.SetParameters(new[] { LN.Mean, 8d });

            var expected = new LnNormal(120, 8);
            Assert.IsTrue(LN.ParametersValid);
            Assert.AreEqual(expected.Mu, LN.Mu);
            Assert.AreEqual(expected.Sigma, LN.Sigma);
            Assert.AreEqual(expected.InverseCDF(0.9), LN.InverseCDF(0.9));

            // A change to a logarithmic parameter replaces the kept values
            LN.SetParameters(new[] { 120d, -1d });
            LN.Mu = 2d;
            LN.Sigma = 0.5d;
            Assert.IsTrue(LN.ParametersValid);
            Assert.AreEqual(Math.Exp(2.125d), LN.Mean, 1E-12);
        }

        /// <summary>
        /// Compare analytical moments against numerical integration.
        /// </summary>
        [TestMethod()]
        public void Test_Moments()
        {
            var dist = new LnNormal(10, 5);
            var mom = dist.CentralMoments(1E-8);
            Assert.AreEqual(dist.Mean, mom[0], 1E-2);
            Assert.AreEqual(dist.StandardDeviation, mom[1], 1E-2);
            Assert.AreEqual(dist.Skewness, mom[2], 1E-2);
            Assert.AreEqual(dist.Kurtosis, mom[3], 1E-2);
        }

        /// <summary>
        /// Testing mean function.
        /// </summary>
        [TestMethod()]
        public void Test_Mean()
        {
            var LN = new LnNormal();
            Assert.AreEqual(1.142e26, LN.Mean,  1e30);

            var LN2 = new LnNormal(1, 1);
            Assert.AreEqual(1, LN2.Mean,1e-04);
        }

        /// <summary>
        /// Testing median function.
        /// </summary>
        [TestMethod()]
        public void Test_Median()
        {
            var LN = new LnNormal();
            Assert.AreEqual(7.07106, LN.Median,1e-05);

            var LN2 = new LnNormal(1, 1);
            Assert.AreEqual(0.707106, LN2.Median, 1e-05);
        }

        /// <summary>
        /// Testing mode function.
        /// </summary>
        [TestMethod()]
        public void Test_Mode()
        {
            var LN = new LnNormal();
            Assert.AreEqual(3.5355, LN.Mode, 1e-04);

            var LN2 = new LnNormal(1, 1);
            Assert.AreEqual(0.35355, LN2.Mode,1e-04);
        }

        /// <summary>
        /// Testing standard deviation function.
        /// </summary>
        [TestMethod()]
        public void Test_StandardDeviation()
        {
            var LN = new LnNormal();
            Assert.AreEqual(5.92e47, LN.StandardDeviation, 1e49);

            var LN2 = new LnNormal(1, 1);
            Assert.AreEqual(1, LN2.StandardDeviation,1e-4);
        }

        /// <summary>
        /// Testing skew function.
        /// </summary>
        [TestMethod()]
        public void Test_Skewness()
        {
            var LN = new LnNormal();
            Assert.AreEqual(1.39e65, LN.Skewness, 1e67);

            var LN2 = new LnNormal(1, 1);
            Assert.AreEqual(4, LN2.Skewness, 1e-04);
        }

        /// <summary>
        /// Testing Kurtosis
        /// </summary>
        [TestMethod()]
        public void Test_Kurtosis()
        {
            var LN = new LnNormal(1,1);
            Assert.AreEqual(41, LN.Kurtosis, 1e-04);
        }

        /// <summary>
        /// Testing Minimum and Maximum functions are 0 and infinity, respectively.
        /// </summary>
        [TestMethod()]
        public void Test_MinMax()
        {
            var LN = new LnNormal();
            Assert.AreEqual(0,LN.Minimum);
            Assert.AreEqual(double.PositiveInfinity,LN.Maximum);

            var LN2 = new LnNormal(1, 1);
            Assert.AreEqual(0,LN2.Minimum);
            Assert.AreEqual(double.PositiveInfinity,LN2.Maximum);
        }

        /// <summary>
        /// Testing PDF method.
        /// </summary>
        [TestMethod()]
        public void Test_PDF()
        {
            var LN = new LnNormal();
            Assert.AreEqual(0.03033, LN.PDF(1),  1e-04);
            Assert.AreEqual(0, LN.PDF(-1));

            var LN2 = new LnNormal(2.5, 2.5);
            Assert.AreEqual(0.303322, LN2.PDF(0.5), 1e-04);
        }

        /// <summary>
        /// Testing CDF method.
        /// </summary>
        [TestMethod()]
        public void Test_CDF()
        {
            var LN = new LnNormal(2.5,2.5);
            Assert.AreEqual(0.06465, LN.CDF(0.5), 1e-05);
            Assert.AreEqual(0.17046, LN.CDF(0.8), 1e-05);
        }

        /// <summary>
        /// Testing inverse cdf method.
        /// </summary>
        [TestMethod()]
        public void Test_InverseCDF()
        {
            var LN = new LnNormal();
            Assert.AreEqual(0,LN.InverseCDF(0));
            Assert.AreEqual(double.PositiveInfinity,LN.InverseCDF(1));
            Assert.AreEqual(7.07106, LN.InverseCDF(0.5),1e-04);
        }

        /// <summary>
        /// The log density equals the expression written with Math.Log(Tools.Sqrt2PI) bit for bit.
        /// </summary>
        [TestMethod()]
        public void Test_LogPDF_LogSqrt2PIConstant()
        {
            Assert.AreEqual(Numerics.Tools.LogSqrt2PI, Math.Log(Numerics.Tools.Sqrt2PI), 0.0);
            foreach (var LN in new[] { new LnNormal(), new LnNormal(1, 0.1), new LnNormal(1E-3, 5E-3), new LnNormal(1E6, 3E6) })
            {
                foreach (double x in new[] { double.Epsilon, 1E-300, 1E-3, 0.5, 1d, 7d, 100d, 1E6, 1E300 })
                {
                    double logX = Math.Log(x);
                    double z = DistributionNumerics.Standardize(logX, LN.Mu, LN.Sigma);
                    double expected = -0.5d * z * z - Math.Log(LN.Sigma) - Math.Log(Numerics.Tools.Sqrt2PI) - logX;
                    Assert.AreEqual(expected, LN.LogPDF(x), 0.0, $"x {x:R}");
                }
                Assert.AreEqual(double.NegativeInfinity, LN.LogPDF(0d));
            }
        }
    }
}
