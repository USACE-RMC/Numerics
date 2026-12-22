using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Data;
using Numerics.Distributions;
using Numerics.Functions;

namespace Functions
{
    /// <summary>
    /// Unit tests for the function classes
    /// </summary>
    /// <remarks>
    ///      <b> Authors: </b>
    /// <list type="bullet">
    /// <item><description>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </description></item>
    /// <item><description>
    ///     Sadie Niblett, USACE Risk Management Center, sadie.s.niblett@usace.army.mil
    /// </description></item>
    /// </list>
    /// </remarks>
    [TestClass]
    public class Test_Functions
    {
        /// <summary>
        /// Test the linear function
        /// </summary>
        /// <remarks>
        /// <b> References: </b>
        /// Jiang L, Linton O, Tang H, Zhang Y (2023). drcarlate: Improving 
        /// Estimation Efficiency in CAR with Imperfect Compliance. R package version 1.2.0,
        /// https://CRAN.R-project.org/package=drcarlate
        /// </remarks>
        [TestMethod]
        public void Test_Linear_Function()
        {
            // Default constructor with alpha = 0 and beta = 1
            var func0 = new LinearFunction();
            double y0 = func0.Function(6);
            double valid0 = 6;
            Assert.AreEqual(valid0, y0, 1E-6);

            double alpha = -2;
            double beta = 5;
            double sigma = 3;

            var func1 = new LinearFunction(alpha, beta);
            double y1 = func1.Function(6);
            double valid1 = (5 * 6) + -2;
            Assert.AreEqual(valid1, y1, 1E-6);

            var func2 = new LinearFunction(alpha, beta, sigma);
            double y2 = func2.Function(6);
            Assert.AreEqual(valid1, y2, 1E-6);

            func2.ConfidenceLevel = 0.75;
            double y3 = func2.Function(6);
            // Found using R's norminv() function for ϵ from the "drcarlate" package
            double valid3 = 30.0234692505882;
            Assert.AreEqual(valid3, y3, 1E-6);
        }

        /// <summary>
        /// Test that the inverse of the linear function against the linear function itself
        /// </summary>
        [TestMethod]
        public void Test_Linear_Function_Inverse()
        {
            var func = new LinearFunction(10, 0.5, 20);
            double y = func.Function(400);
            double x = func.InverseFunction(y);
            Assert.AreEqual(400, x, 1E-6);

            func.ConfidenceLevel = 0.75;
            double yy = func.Function(400);
            double xx = func.InverseFunction(yy);
            Assert.AreEqual(400, xx, 1E-6);
        }

        /// <summary>
        /// Test the power function
        /// </summary>
        /// <remarks>
        /// <b> References: </b>
        /// Jiang L, Linton O, Tang H, Zhang Y (2023). drcarlate: Improving 
        /// Estimation Efficiency in CAR with Imperfect Compliance. R package version 1.2.0,
        /// https://CRAN.R-project.org/package=drcarlate
        /// </remarks>
        [TestMethod]
        public void Test_Power_Function()
        {
            // Default constructor with alpha = 1, beta = 1.5, and xi = 0
            var func0 = new PowerFunction();
            var y0 = func0.Function(6);
            var valid0 = 1 * Math.Pow(6 - 0, 1.5);
            Assert.AreEqual(valid0, y0, 1E-6);

            double alpha = 5;
            double beta = 2;
            double sigma = 3;
            double xi = 0;

            var func1 = new PowerFunction(alpha, beta, xi);
            double y1 = func1.Function(6);
            double valid1 = alpha * Math.Pow(6 - xi, beta);
            Assert.AreEqual(valid1, y1, 1E-6);

            var func2 = new PowerFunction(alpha, beta, xi, sigma);
            double y2 = func2.Function(6);
            Assert.AreEqual(valid1, y2, 1E-6);

            func2.ConfidenceLevel = 0.75;
            double y3 = func2.Function(6);
            // Found using R's norminv() function for ϵ from the "drcarlate" package
            double valid3 = 1361.61408399941;
            Assert.AreEqual(valid3, y3, 1E-6);
        }

        /// <summary>
        /// Test the inverse of the power function against the power function itself
        /// </summary>
        [TestMethod]
        public void Test_Power_Function_Inverse()
        {
            var func = new PowerFunction(10, 2, 0,0.1);
            double y = func.Function(400);
            double x = func.InverseFunction(y);
            Assert.AreEqual(400, x, 1E-6);

            func.ConfidenceLevel = 0.75;
            double yy = func.Function(400);
            double xx = func.InverseFunction(yy);
            Assert.AreEqual(400, xx, 1E-6);
        }

        /// <summary>
        /// Test the inverse power function
        /// </summary>
        /// <remarks>
        /// <b> References: </b>
        /// Jiang L, Linton O, Tang H, Zhang Y (2023). drcarlate: Improving 
        /// Estimation Efficiency in CAR with Imperfect Compliance. R package version 1.2.0,
        /// https://CRAN.R-project.org/package=drcarlate
        /// </remarks>
        [TestMethod]
        public void Test_InversePower_Function()
        {
            double alpha = 5;
            double beta = 2;
            double sigma = 3;
            double xi = 0;

            var func = new PowerFunction(alpha, beta, xi);
            func.IsInverse = true;
            double y = func.Function(6);
            double valid = Math.Sqrt(6 / alpha) + xi;
            Assert.AreEqual(valid, y, 1E-6);

            var func2 = new PowerFunction(alpha, beta, xi, sigma);
            func2.IsInverse = true;
            double y2 = func2.Function(6);
            Assert.AreEqual(valid, y2, 1E-6);

            func2.ConfidenceLevel = 0.75;
            double y3 = func2.Function(6);
            // Found using R's norminv() function for ϵ from the "drcarlate" package
            double valid3 = 0.398290417772997;
            Assert.AreEqual(valid3, y3, 1E-6);
        }

        /// <summary>
        /// Test the inverse of the inverse of the power function against the inverse power function itself
        /// </summary>
        [TestMethod]
        public void Test_InversePower_Function_Inverse()
        {
            var func = new PowerFunction(10, 2, 0, 0.1);
            func.IsInverse = true;
            double y = func.Function(6);
            double x = func.InverseFunction(y);
            Assert.AreEqual(6, x, 1E-6);

            func.ConfidenceLevel = 0.75;
            double yy = func.Function(6);
            double xx = func.InverseFunction(yy);
            Assert.AreEqual(6, xx, 1E-6);
        }

        /// <summary>
        /// The inverse form with a location: a rating curve, flow = 20 (stage - 480)^1.6, solved for the stage. The
        /// location belongs to the stage, so a flow below 480 is not limited by it.
        /// </summary>
        /// <param name="flow">The flow.</param>
        /// <param name="stage">The stage, worked by hand as 480 + (flow / 20)^(1 / 1.6).</param>
        [TestMethod]
        [DataRow(10d, 480.6484197773)]
        [DataRow(100d, 482.7343635285)]
        [DataRow(479d, 487.2789032793)]
        [DataRow(481d, 487.2978834871)]
        [DataRow(5000d, 511.5291676224)]
        public void Test_InversePower_Function_WithALocation(double flow, double stage)
        {
            Assert.AreEqual(stage, 480d + Math.Pow(flow / 20d, 1d / 1.6d), 1E-7, "The expected value itself.");

            var inverse = new PowerFunction(20, 1.6, 480) { IsInverse = true, Maximum = 1E6 };
            var forward = new PowerFunction(20, 1.6, 480) { Maximum = 1E6 };
            Assert.AreEqual(stage, inverse.Function(flow), 1E-7);
            Assert.AreEqual(flow, forward.Function(inverse.Function(flow)), 1E-6 * flow);
            Assert.AreEqual(flow, inverse.InverseFunction(inverse.Function(flow)), 1E-6 * flow);

            // The same with a residual at the 75th percentile: ln(flow) is shifted by -0.1 z
            var uncertain = new PowerFunction(20, 1.6, 480, 0.1) { IsInverse = true, Maximum = 1E6, ConfidenceLevel = 0.75 };
            double shifted = 480d + Math.Pow(flow * Math.Exp(-0.1 * 0.674489750196082) / 20d, 1d / 1.6d);
            Assert.AreEqual(shifted, uncertain.Function(flow), 1E-7);
            Assert.AreEqual(flow, uncertain.InverseFunction(uncertain.Function(flow)), 1E-6 * flow);
        }

        /// <summary>
        /// The lower limit of the input is the location in the forward form and zero in the inverse form. An input at or
        /// below it gives the value at the limit.
        /// </summary>
        [TestMethod]
        public void Test_Power_Function_LowerLimit()
        {
            var function = new PowerFunction(20, 1.6, 480);
            Assert.AreEqual(480d, function.Minimum);
            Assert.AreEqual(0d, function.Function(400), 1E-12);
            Assert.AreEqual(0d, function.Function(480), 1E-12);

            function.IsInverse = true;
            Assert.AreEqual(0d, function.Minimum);
            Assert.AreEqual(480d, function.Function(0), 1E-6);
            Assert.AreEqual(480d, function.Function(-5), 1E-6);
            Assert.ThrowsExactly<NotSupportedException>(() => function.Minimum = 1d);
        }

        /// <summary>
        /// Test the tabular function
        /// </summary>
        [TestMethod]
        public void Test_Tabular_Function()
        {
            var XArray = new double[] { 50, 100, 150, 200, 250 };
            var YArray = new UnivariateDistributionBase[] { new Deterministic(100), new Deterministic(200), new Deterministic(300), new Deterministic(400), new Deterministic(500) };
            
            var opd = new UncertainOrderedPairedData(XArray, YArray, true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Deterministic);
            var func = new TabularFunction(opd) { XTransform = Transform.Logarithmic, YTransform = Transform.None };

            // Given X
            double X = 50.0;
            double Y = func.Function(X);
            Assert.AreEqual(100.0, Y);

            // Given Y
            double Y2 = 100d;
            double X2 = func.InverseFunction(Y2);
            Assert.AreEqual(50.0, X);

            // Given X - Interpolation
            double X3 = 75.0d;
            double Y3 = func.Function(X3);
            // Basic interpolation formula: y = y1 + (y2 - y1)/(x2 - x1) * (x-x1)
            // Here the x values are logarithmic transformed
            double validY = 100 + (200 - 100) / (Math.Log(100) - Math.Log(50)) * (Math.Log(75) - Math.Log(50));
            Assert.AreEqual(validY, Y3, 1E-6);

            // Given Y - Interpolation
            double Y4 = 100 + (200 - 100) / (Math.Log(100) - Math.Log(50)) * (Math.Log(75) - Math.Log(50));
            double X4 = func.InverseFunction(Y4);
            Assert.AreEqual(75, X4, 1E-6);
        }

        /// <summary>
        /// The extrapolation default (None) must reproduce the endpoint hold exactly,
        /// in every transform space, for both lookup directions. This is the bit-identity gate for
        /// the tabular function's extrapolation property.
        /// </summary>
        [TestMethod]
        public void Test_Tabular_Extrapolation_DefaultNone_MatchesEndpointHold()
        {
            var XArray = new double[] { 50, 100, 150, 200, 250 };
            var YArray = new UnivariateDistributionBase[] { new Deterministic(100), new Deterministic(200), new Deterministic(300), new Deterministic(400), new Deterministic(500) };
            var opd = new UncertainOrderedPairedData(XArray, YArray, true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Deterministic);

            var func = new TabularFunction(opd);
            Assert.AreEqual(ExtrapolationSides.None, func.Extrapolation);

            // Out-of-range lookups hold the endpoint ordinates, both directions.
            Assert.AreEqual(100.0, func.Function(10.0));
            Assert.AreEqual(500.0, func.Function(1000.0));
            Assert.AreEqual(50.0, func.InverseFunction(10.0));
            Assert.AreEqual(250.0, func.InverseFunction(1000.0));

            // Same hold under a logarithmic lookup axis.
            var logFunc = new TabularFunction(opd) { XTransform = Transform.Logarithmic };
            Assert.AreEqual(100.0, logFunc.Function(10.0));
            Assert.AreEqual(500.0, logFunc.Function(1000.0));

            // Exact endpoints are returned unchanged even when extrapolation is enabled.
            var bothFunc = new TabularFunction(opd) { Extrapolation = ExtrapolationSides.Both };
            Assert.AreEqual(100.0, bothFunc.Function(50.0));
            Assert.AreEqual(500.0, bothFunc.Function(250.0));
        }

        /// <summary>
        /// Sided extension of the boundary segments, hand-computed in each transform space, for
        /// both lookup directions, including the one-sided holds and the negative-Y floor.
        /// </summary>
        [TestMethod]
        public void Test_Tabular_Extrapolation_SidedExtension()
        {
            var XArray = new double[] { 50, 100, 150, 200, 250 };
            var YArray = new UnivariateDistributionBase[] { new Deterministic(100), new Deterministic(200), new Deterministic(300), new Deterministic(400), new Deterministic(500) };
            var opd = new UncertainOrderedPairedData(XArray, YArray, true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Deterministic);

            // Linear space: both boundary segments have slope 2.
            var both = new TabularFunction(opd) { Extrapolation = ExtrapolationSides.Both };
            Assert.AreEqual(50.0, both.Function(25.0), 1E-10);
            Assert.AreEqual(600.0, both.Function(300.0), 1E-10);
            Assert.AreEqual(25.0, both.InverseFunction(50.0), 1E-10);
            Assert.AreEqual(300.0, both.InverseFunction(600.0), 1E-10);

            // One-sided policies hold the other side.
            var below = new TabularFunction(opd) { Extrapolation = ExtrapolationSides.Below };
            Assert.AreEqual(50.0, below.Function(25.0), 1E-10);
            Assert.AreEqual(500.0, below.Function(300.0));
            var above = new TabularFunction(opd) { Extrapolation = ExtrapolationSides.Above };
            Assert.AreEqual(100.0, above.Function(25.0));
            Assert.AreEqual(600.0, above.Function(300.0), 1E-10);

            // Logarithmic lookup axis: extension is linear in (ln x, y).
            var logBoth = new TabularFunction(opd) { XTransform = Transform.Logarithmic, Extrapolation = ExtrapolationSides.Both };
            double validBelow = 100 + (200 - 100) / (Math.Log(100) - Math.Log(50)) * (Math.Log(25) - Math.Log(50));
            double validAbove = 400 + (500 - 400) / (Math.Log(250) - Math.Log(200)) * (Math.Log(500) - Math.Log(200));
            Assert.AreEqual(validBelow, logBoth.Function(25.0), 1E-10);
            Assert.AreEqual(validAbove, logBoth.Function(500.0), 1E-10);

            // Normal-Z ordinate axis: extension is linear in z and back-transforms into (0, 1).
            var pArray = new double[] { 1, 2, 3 };
            var pYArray = new UnivariateDistributionBase[] { new Deterministic(0.2), new Deterministic(0.5), new Deterministic(0.8) };
            var pOpd = new UncertainOrderedPairedData(pArray, pYArray, true, SortOrder.Ascending, true, SortOrder.Ascending, UnivariateDistributionType.Deterministic);
            var zFunc = new TabularFunction(pOpd) { YTransform = Transform.NormalZ, Extrapolation = ExtrapolationSides.Both };
            double z02 = Normal.StandardZ(0.2);
            double z05 = Normal.StandardZ(0.5);
            double validZ = Normal.StandardCDF(z02 + (z05 - z02) / (2.0 - 1.0) * (0.0 - 1.0));
            double yZ = zFunc.Function(0.0);
            Assert.AreEqual(validZ, yZ, 1E-12);
            Assert.IsTrue(yZ > 0.0 && yZ < 1.0);

            // The negative-Y floor still binds under extension.
            var floored = new TabularFunction(opd) { Extrapolation = ExtrapolationSides.Both, AllowNegativeYValues = false };
            Assert.AreEqual(0.0, floored.Function(-25.0));
        }

        /// <summary>
        /// A value the curve never reaches is inverted to the end of the range it is nearest, and not to NaN: below zero in the
        /// forward form, and below ξ in the inverse form.
        /// </summary>
        [TestMethod]
        [DataRow(false, 1.5, -1d, 3d)]
        [DataRow(false, 1.5, 0d, 3d)]
        [DataRow(false, -1.5, -1d, 1000d)]
        [DataRow(true, 1.5, 2d, 0d)]
        [DataRow(true, 1.5, 3d, 0d)]
        [DataRow(true, -1.5, 2d, 1000d)]
        public void Test_PowerFunction_InverseOfAValueTheCurveNeverReaches(bool isInverse, double beta, double y, double expected)
        {
            var function = new PowerFunction(2d, beta, 3d, 0.2d) { IsInverse = isInverse, Maximum = 1000d };
            foreach (double confidenceLevel in new[] { -1d, 0.1d, 0.9d })
            {
                function.ConfidenceLevel = confidenceLevel;
                Assert.AreEqual(expected, function.InverseFunction(y), 0d);
                // A value on the curve still comes back
                Assert.AreEqual(50d, function.InverseFunction(function.Function(50d)), 1E-9);
            }
        }

        /// <summary>
        /// The mean curve is sampled on first use and equals the table's own mean curve, in whatever order the confidence
        /// level is set. A function that is only evaluated at a confidence level never samples the mean curve, whose mean is a
        /// numerical integration for a censored PERT.
        /// </summary>
        [TestMethod]
        public void Test_Tabular_MeanCurve_IsSampledOnFirstUse()
        {
            var data = new UncertainOrderedPairedData(true, SortOrder.Ascending, false, SortOrder.None, UnivariateDistributionType.PertPercentile)
            {
                new UncertainOrdinate(592d, new PertPercentile(0d, 0d, 1d) { MinAllowableValue = 0d }),
                new UncertainOrdinate(605d, new PertPercentile(4d, 11d, 20d) { MinAllowableValue = 0d }),
                new UncertainOrdinate(615.8, new PertPercentile(14d, 25d, 36d) { MinAllowableValue = 0d })
            };
            double mean = data.CurveSample().GetYFromX(600d);
            double upper = data.CurveSample(0.9).GetYFromX(600d);
            var curve = typeof(TabularFunction).GetField("_curve", System.Reflection.BindingFlags.Instance | System.Reflection.BindingFlags.NonPublic)!;

            var function = new TabularFunction(data);
            Assert.IsNull(curve.GetValue(function), "The constructor does not sample the mean curve.");
            function.ConfidenceLevel = 0.9;
            Assert.AreEqual(upper, function.Function(600d), 0d);
            function.ConfidenceLevel = -1d;
            Assert.IsNull(curve.GetValue(function));
            Assert.AreEqual(mean, function.Function(600d), 0d);
            Assert.AreSame(curve.GetValue(function), Evaluate(function), "One mean curve serves every evaluation.");

            object Evaluate(TabularFunction evaluated)
            {
                evaluated.Function(610d);
                return curve.GetValue(evaluated);
            }
        }

        /// <summary>
        /// A power function with a positive exponent is exactly zero at its location and below it, and its inverse form is
        /// exactly the location at zero and below it, for any location and with or without a confidence level. With a
        /// negative exponent the curve is unbounded there and keeps its large finite value.
        /// </summary>
        [TestMethod]
        [DataRow(0d, 0.1d)]
        [DataRow(0d, 1.5d)]
        [DataRow(0.5d, 0.1d)]
        [DataRow(100d, 0.1d)]
        public void Test_PowerFunction_IsZeroAtItsLocation(double xi, double beta)
        {
            foreach (double level in new[] { -1d, 0.9d })
            {
                var forward = new PowerFunction(2d, beta, xi, 0.2d) { ConfidenceLevel = level };
                Assert.AreEqual(0d, forward.Function(xi), 0d);
                Assert.AreEqual(0d, forward.Function(xi - 1d), 0d);
                var inverse = new PowerFunction(2d, 10d, xi, 0.2d) { IsInverse = true, ConfidenceLevel = level };
                Assert.AreEqual(xi, inverse.Function(0d), 0d);
                Assert.AreEqual(xi, inverse.Function(-1d), 0d);
            }
            Assert.IsGreaterThan(1E15, new PowerFunction(1d, -1d, 0d).Function(0d));
        }
    }
}
