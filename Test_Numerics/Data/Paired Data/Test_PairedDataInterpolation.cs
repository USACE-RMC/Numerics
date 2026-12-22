using System;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Data;

namespace Data.PairedData
{
    /// <summary>
    /// Unit tests for the OrderedPairedData interpolation methods
    /// </summary>
    /// <remarks>
    ///      <b> Authors: </b>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </remarks>
    [TestClass]
    public class Test_PairedDataInterpolation
    {
        /// <summary>
        /// Test the sequential search method within the OrderedPairedData class
        /// </summary>
        [TestMethod()]
        public void Test_Sequential()
        {
            // ASC
            var opd = new OrderedPairedData(true, SortOrder.Ascending, false, SortOrder.Ascending);
            for (int i = 1; i <= 1000; i++)
                opd.Add(new Ordinate(i, i));
            // X
            var lo = opd.SequentialSearchX(872.5d);
            Assert.AreEqual(871, lo);
            // Y
            lo = opd.SequentialSearchY(872.5d);
            Assert.AreEqual(871, lo);

            // DSC
            opd = new OrderedPairedData(true, SortOrder.Descending, false, SortOrder.Descending);
            for (int i = 1000; i >= 1; i--)
                opd.Add(new Ordinate(i, i));
            // X
            lo = opd.SequentialSearchX(872.5d);
            Assert.AreEqual(127, lo);
            // Y
            lo = opd.SequentialSearchY(872.5d);
            Assert.AreEqual(127, lo);

        }

        /// <summary>
        /// Verify that correlated smart searches, which genuinely reach the hunt path, return the
        /// same bracket indexes as direct bisection searches.
        /// </summary>
        /// <remarks>
        /// The correlated-search window scales as Count^0.25 (5 for this 1000-point collection), so a
        /// sweep stepping about one index per query keeps the correlated flag set after the first call
        /// and <see cref="OrderedPairedData.SearchX(double)"/> answers from the hunt path. The former
        /// never-assigned window of 0 reported correlated only on an exact index repeat, which left the
        /// hunt branch effectively unreachable; hunt and bisection must return the same bracket.
        /// </remarks>
        [TestMethod()]
        public void Test_SmartSearch_HuntPathMatchesBisection()
        {
            var opd = new OrderedPairedData(true, SortOrder.Ascending, false, SortOrder.Ascending);
            for (int i = 1; i <= 1000; i++)
                opd.Add(new Ordinate(i, i));

            for (double value = 500.3; value <= 540.0; value += 1.7)
            {
                Assert.AreEqual(opd.BisectionSearchX(value), opd.SearchX(value));
                Assert.AreEqual(opd.BisectionSearchY(value), opd.SearchY(value));
            }
        }

        /// <summary>
        /// Test the bisection search method within the OrderedPairedData class
        /// </summary>
        [TestMethod()]
        public void Test_Bisection()
        {
            // ASC
            var opd = new OrderedPairedData(true, SortOrder.Ascending, false, SortOrder.Ascending);
            for (int i = 1; i <= 1000; i++)
                opd.Add(new Ordinate(i, i));
            // X
            var lo = opd.BisectionSearchX(872.5d);
            Assert.AreEqual(871, lo);
            // Y
            lo = opd.BisectionSearchY(872.5d);
            Assert.AreEqual(871, lo);

            // DSC
            opd = new OrderedPairedData(true, SortOrder.Descending, false, SortOrder.Descending);
            for (int i = 1000; i >= 1; i--)
                opd.Add(new Ordinate(i, i));
            // X
            lo = opd.BisectionSearchX(872.5d);
            Assert.AreEqual(127, lo);
            // Y
            lo = opd.BisectionSearchY(872.5d);
            Assert.AreEqual(127, lo);

        }

        /// <summary>
        /// Test the Hunt search method within the OrderedPairedData class
        /// </summary>
        [TestMethod()]
        public void Test_Hunt()
        {
            // ASC
            var opd = new OrderedPairedData(true, SortOrder.Ascending, false, SortOrder.Ascending);
            for (int i = 1; i <= 1000; i++)
                opd.Add(new Ordinate(i, i));
            // X
            var lo = opd.HuntSearchX(872.5d);
            Assert.AreEqual(871, lo);
            // Y
            lo = opd.HuntSearchY(872.5d);
            Assert.AreEqual(871, lo);

            // DSC
            opd = new OrderedPairedData(true, SortOrder.Descending, false, SortOrder.Descending);
            for (int i = 1000; i >= 1; i--)
                opd.Add(new Ordinate(i, i));
            // X
            lo = opd.HuntSearchX(872.5d);
            Assert.AreEqual(127, lo);
            // Y
            lo = opd.HuntSearchY(872.5d);
            Assert.AreEqual(127, lo);

        }

        /// <summary>
        /// Test linear interpolation
        /// </summary>
        [TestMethod()]
        public void Test_Lin()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Ascending, true, SortOrder.Ascending);
            double X = 75d;
            double Y = opd.GetYFromX(X);
            Assert.AreEqual(150.0d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y);
            Assert.AreEqual(X, xFromY, 1E-6);

        }

        /// <summary>
        /// Test linear interpolation with a logarithmic transform on y
        /// </summary>
        [TestMethod()]
        public void Test_LinLog()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Ascending, true, SortOrder.Ascending);
            double X = 75d;
            double Y = opd.GetYFromX(X, Transform.None, Transform.Logarithmic);
            Assert.AreEqual(141.42135623731d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.None, Transform.Logarithmic);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with a logarithmic transform on x
        /// </summary>
        [TestMethod()]
        public void Test_LogLin()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Ascending, true, SortOrder.Ascending);
            double X = 75d;
            double Y = opd.GetYFromX(X, Transform.Logarithmic, Transform.None);
            Assert.AreEqual(158.496250072116d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.Logarithmic, Transform.None);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with a logarithmic transform on x and y
        /// </summary>
        [TestMethod()]
        public void Test_LogLog()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Ascending, true, SortOrder.Ascending);
            double X = 75d;
            double Y = opd.GetYFromX(X, Transform.Logarithmic, Transform.Logarithmic);
            Assert.AreEqual(150.0d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.Logarithmic, Transform.Logarithmic);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with a normal z transform on y
        /// </summary>
        [TestMethod()]
        public void Test_LinZ()
        {
            var XArray = new double[] { 0.05d, 0.1d, 0.15d, 0.2d, 0.25d };
            var YArray = new double[] { 0.1d, 0.2d, 0.3d, 0.4d, 0.5d };

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Ascending, true, SortOrder.Ascending);
            double X = 0.18d;
            double Y = opd.GetYFromX(X, Transform.None, Transform.NormalZ);
            Assert.AreEqual(0.358762529d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.None, Transform.NormalZ);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with a normal z transform on x
        /// </summary>
        [TestMethod()]
        public void Test_ZLin()
        {
            var XArray = new double[] { 0.05d, 0.1d, 0.15d, 0.2d, 0.25d };
            var YArray = new double[] { 0.1d, 0.2d, 0.3d, 0.4d, 0.5d };

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Ascending, true, SortOrder.Ascending);
            double X = 0.18d;
            double Y = opd.GetYFromX(X, Transform.NormalZ, Transform.None);
            Assert.AreEqual(0.362146174d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.NormalZ, Transform.None);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with a normal z transform on both x and y
        /// </summary>
        [TestMethod()]
        public void Test_ZZ()
        {
            var XArray = new double[] { 0.05d, 0.1d, 0.15d, 0.2d, 0.25d };
            var YArray = new double[] { 0.1d, 0.2d, 0.3d, 0.4d, 0.5d };

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Ascending, true, SortOrder.Ascending);
            double X = 0.18d;
            double Y = opd.GetYFromX(X, Transform.NormalZ, Transform.NormalZ);
            Assert.AreEqual(0.36093855992815d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.NormalZ, Transform.NormalZ);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with the values reversed
        /// </summary>
        [TestMethod()]
        public void Test_RevLinear()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            Array.Reverse(XArray);
            Array.Reverse(YArray);

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Descending, true, SortOrder.Descending);
            double X = 75d;
            double Y = opd.GetYFromX(X);
            Assert.AreEqual(150.0d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with the values reversed and a logarithmic transform on y
        /// </summary>
        [TestMethod()]
        public void Test_RevLinLog()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            Array.Reverse(XArray);
            Array.Reverse(YArray);

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Descending, true, SortOrder.Descending);
            double X = 75d;
            double Y = opd.GetYFromX(X, Transform.None, Transform.Logarithmic);
            Assert.AreEqual(141.42135623731d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.None, Transform.Logarithmic);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with the values reversed and a logarithmic transform on x
        /// </summary>
        [TestMethod()]
        public void Test_RevLogLin()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            Array.Reverse(XArray);
            Array.Reverse(YArray);

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Descending, true, SortOrder.Descending);
            double X = 75d;
            double Y = opd.GetYFromX(X, Transform.Logarithmic, Transform.None);
            Assert.AreEqual(158.496250072116d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.Logarithmic, Transform.None);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with the values reversed and a logarithmic transform on x and y
        /// </summary>
        [TestMethod()]
        public void Test_RevLogLog()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            Array.Reverse(XArray);
            Array.Reverse(YArray);

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Descending, true, SortOrder.Descending);
            double X = 75d;
            double Y = opd.GetYFromX(X, Transform.Logarithmic, Transform.Logarithmic);
            Assert.AreEqual(150.0d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.Logarithmic, Transform.Logarithmic);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with the values reversed and a normal z transform on y
        /// </summary>
        [TestMethod()]
        public void Test_RevLinZ()
        {
            var XArray = new double[] { 0.05d, 0.1d, 0.15d, 0.2d, 0.25d };
            var YArray = new double[] { 0.1d, 0.2d, 0.3d, 0.4d, 0.5d };
            Array.Reverse(XArray);
            Array.Reverse(YArray);

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Descending, true, SortOrder.Descending);
            double X = 0.18d;
            double Y = opd.GetYFromX(X, Transform.None, Transform.NormalZ);
            Assert.AreEqual(0.358762529d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.None, Transform.NormalZ);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with the values reversed and a normal z transform on x
        /// </summary>
        [TestMethod()]
        public void Test_RevZLin()
        {
            var XArray = new double[] { 0.05d, 0.1d, 0.15d, 0.2d, 0.25d };
            var YArray = new double[] { 0.1d, 0.2d, 0.3d, 0.4d, 0.5d };
            Array.Reverse(XArray);
            Array.Reverse(YArray);

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Descending, true, SortOrder.Descending);
            double X = 0.18d;
            double Y = opd.GetYFromX(X, Transform.NormalZ, Transform.None);
            Assert.AreEqual(0.362146174d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.NormalZ, Transform.None);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation with the values reversed and a normal z transform on x and y
        /// </summary>
        [TestMethod()]
        public void Test_RevZZ()
        {
            var XArray = new double[] { 0.05d, 0.1d, 0.15d, 0.2d, 0.25d };
            var YArray = new double[] { 0.1d, 0.2d, 0.3d, 0.4d, 0.5d };
            Array.Reverse(XArray);
            Array.Reverse(YArray);

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Descending, true, SortOrder.Descending);
            double X = 0.18d;
            double Y = opd.GetYFromX(X, Transform.NormalZ, Transform.NormalZ);
            Assert.AreEqual(0.36093855992815d, Y, 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(Y, Transform.NormalZ, Transform.NormalZ);
            Assert.AreEqual(X, xFromY, 1E-6);
        }

        /// <summary>
        /// Test linear interpolation on a list of input values
        /// </summary>
        [TestMethod()]
        public void Test_Lin_List()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };

            // Given X
            var opd = new OrderedPairedData(XArray, YArray, true, SortOrder.Ascending, true, SortOrder.Ascending);
            double X = 75d;
            double Y = opd.GetYFromX(X);
            Assert.AreEqual(150.0d, Y, 1E-6);

            var yVals = opd.GetYFromX(XArray);
            for (int i = 1; i < YArray.Length; i++)
                Assert.AreEqual(YArray[i], yVals[i], 1E-6);

            // Given Y
            var xFromY = opd.GetXFromY(yVals);
            for (int i = 1; i < YArray.Length; i++)
                Assert.AreEqual(XArray[i], xFromY[i], 1E-6);
        }

        /// <summary>
        /// Regression pin for the default out-of-range behavior: with no extrapolation requested,
        /// lookups hold the boundary ordinate on both sides, at and beyond the endpoints, for
        /// ascending and descending tables and for transformed axes. This is the bit-identity gate
        /// for ExtrapolationSides.None.
        /// </summary>
        [TestMethod]
        public void Test_Extrapolation_DefaultNone_MatchesEndpointHold()
        {
            // Ascending, no transforms.
            var asc = new OrderedPairedData(new double[] { 1d, 2d, 4d, 8d }, new double[] { 10d, 20d, 40d, 80d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            Assert.AreEqual(30d, asc.GetYFromX(3d), 1E-12);
            Assert.AreEqual(10d, asc.GetYFromX(1d), 0d);
            Assert.AreEqual(80d, asc.GetYFromX(8d), 0d);
            Assert.AreEqual(10d, asc.GetYFromX(0.5d), 0d);
            Assert.AreEqual(80d, asc.GetYFromX(16d), 0d);
            Assert.AreEqual(1d, asc.GetXFromY(5d), 0d);
            Assert.AreEqual(8d, asc.GetXFromY(100d), 0d);

            // Descending X, no transforms.
            var desc = new OrderedPairedData(new double[] { 8d, 4d, 2d, 1d }, new double[] { 10d, 20d, 40d, 80d }, true, SortOrder.Descending, true, SortOrder.Ascending);
            Assert.AreEqual(10d, desc.GetYFromX(16d), 0d);
            Assert.AreEqual(80d, desc.GetYFromX(0.5d), 0d);

            // Logarithmic axes hold the raw boundary ordinates as well.
            var logs = new OrderedPairedData(new double[] { 1d, 10d, 100d }, new double[] { 2d, 20d, 200d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            Assert.AreEqual(2d, logs.GetYFromX(0.1d, Transform.Logarithmic, Transform.Logarithmic), 0d);
            Assert.AreEqual(200d, logs.GetYFromX(1000d, Transform.Logarithmic, Transform.Logarithmic), 0d);

            // Normal-z probability axis holds too.
            var normz = new OrderedPairedData(new double[] { 1d, 2d, 3d }, new double[] { 0.2d, 0.5d, 0.8d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            Assert.AreEqual(0.2d, normz.GetYFromX(0d, Transform.None, Transform.NormalZ), 0d);
            Assert.AreEqual(0.8d, normz.GetYFromX(4d, Transform.None, Transform.NormalZ), 0d);
        }

        /// <summary>
        /// Linear extrapolation with no transforms: each end extends the boundary segment's secant,
        /// the side flags act independently, and ascending and descending tables agree on the same
        /// underlying line.
        /// </summary>
        [TestMethod]
        public void Test_Extrapolation_LinearBothEnds_NoTransform()
        {
            var asc = new OrderedPairedData(new double[] { 1d, 2d, 4d, 8d }, new double[] { 10d, 20d, 40d, 80d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            // Below: through (1,10)-(2,20) at x = 0.5 -> 5. Above: through (4,40)-(8,80) at x = 10 -> 100.
            Assert.AreEqual(5d, asc.GetYFromX(0.5d, Transform.None, Transform.None, ExtrapolationSides.Both), 1E-12);
            Assert.AreEqual(100d, asc.GetYFromX(10d, Transform.None, Transform.None, ExtrapolationSides.Both), 1E-12);
            // Side selectivity: the unrequested side still holds.
            Assert.AreEqual(5d, asc.GetYFromX(0.5d, Transform.None, Transform.None, ExtrapolationSides.Below), 1E-12);
            Assert.AreEqual(80d, asc.GetYFromX(10d, Transform.None, Transform.None, ExtrapolationSides.Below), 0d);
            Assert.AreEqual(10d, asc.GetYFromX(0.5d, Transform.None, Transform.None, ExtrapolationSides.Above), 0d);
            Assert.AreEqual(100d, asc.GetYFromX(10d, Transform.None, Transform.None, ExtrapolationSides.Above), 1E-12);
            // Exactly at the endpoints the boundary ordinate is returned unchanged.
            Assert.AreEqual(10d, asc.GetYFromX(1d, Transform.None, Transform.None, ExtrapolationSides.Both), 0d);
            Assert.AreEqual(80d, asc.GetYFromX(8d, Transform.None, Transform.None, ExtrapolationSides.Both), 0d);

            // The same line authored descending extrapolates to the same values: below the minimum
            // x of 1 through (2,40)-(1,80) -> 100 at x = 0.5; above the maximum x of 8 through
            // (8,10)-(4,20) -> 5 at x = 10.
            var desc = new OrderedPairedData(new double[] { 8d, 4d, 2d, 1d }, new double[] { 10d, 20d, 40d, 80d }, true, SortOrder.Descending, true, SortOrder.Ascending);
            Assert.AreEqual(100d, desc.GetYFromX(0.5d, Transform.None, Transform.None, ExtrapolationSides.Both), 1E-12);
            Assert.AreEqual(5d, desc.GetYFromX(10d, Transform.None, Transform.None, ExtrapolationSides.Both), 1E-12);
            Assert.AreEqual(100d, desc.GetYFromX(0.5d, Transform.None, Transform.None, ExtrapolationSides.Below), 1E-12);
            Assert.AreEqual(10d, desc.GetYFromX(10d, Transform.None, Transform.None, ExtrapolationSides.Below), 0d);
        }

        /// <summary>
        /// Logarithmic-axis extrapolation extends log-linearly: the table y = 2x on log-log axes
        /// continues to y = 2x beyond both ends.
        /// </summary>
        [TestMethod]
        public void Test_Extrapolation_LogTransform()
        {
            var logs = new OrderedPairedData(new double[] { 1d, 10d, 100d }, new double[] { 2d, 20d, 200d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            Assert.AreEqual(2000d, logs.GetYFromX(1000d, Transform.Logarithmic, Transform.Logarithmic, ExtrapolationSides.Both), 1E-9 * 2000d);
            Assert.AreEqual(0.2d, logs.GetYFromX(0.1d, Transform.Logarithmic, Transform.Logarithmic, ExtrapolationSides.Both), 1E-9 * 0.2d);
        }

        /// <summary>
        /// Normal-z extrapolation extends linearly in standard-normal z and therefore always
        /// back-transforms into (0, 1): the probability ladder 0.2/0.5/0.8 is exactly linear in z,
        /// and the far extension stays a valid probability.
        /// </summary>
        [TestMethod]
        public void Test_Extrapolation_NormalZTransform()
        {
            var normz = new OrderedPairedData(new double[] { 1d, 2d, 3d }, new double[] { 0.2d, 0.5d, 0.8d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            double z05 = Numerics.Distributions.Normal.StandardZ(0.5d);
            double z08 = Numerics.Distributions.Normal.StandardZ(0.8d);
            double expected = Numerics.Distributions.Normal.StandardCDF(z08 + (z08 - z05));
            Assert.AreEqual(expected, normz.GetYFromX(4d, Transform.None, Transform.NormalZ, ExtrapolationSides.Both), 1E-12);
            // Extreme extension stays within [0, 1], saturating at the floating-point boundaries.
            double far = normz.GetYFromX(100d, Transform.None, Transform.NormalZ, ExtrapolationSides.Both);
            Assert.IsGreaterThan(0.999d, far);
            Assert.IsLessThanOrEqualTo(1d, far);
            double low = normz.GetYFromX(-100d, Transform.None, Transform.NormalZ, ExtrapolationSides.Both);
            Assert.IsGreaterThanOrEqualTo(0d, low);
            Assert.IsLessThan(0.001d, low);
        }

        /// <summary>
        /// An extrapolating lookup is pushed through the lookup-axis transform, so the lookup value
        /// must lie in that transform's domain. A NormalZ lookup axis throws outside the unit
        /// interval, where an endpoint hold would answer; a Logarithmic lookup axis answers NaN
        /// for a negative lookup and treats lookups below 1E-16 as 1E-16. These are the documented
        /// domain edges of the transforms, pinned here so a change to them is a deliberate one.
        /// </summary>
        [TestMethod]
        public void Test_Extrapolation_LookupAxisTransformDomain()
        {
            // Probabilities on the lookup axis: x in (0, 1) transformed by NormalZ.
            var probX = new OrderedPairedData(new double[] { 0.2d, 0.5d, 0.8d }, new double[] { 1d, 2d, 3d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            Assert.Throws<ArgumentOutOfRangeException>(() => probX.GetYFromX(-0.01d, Transform.NormalZ, Transform.None, ExtrapolationSides.Below));
            Assert.Throws<ArgumentOutOfRangeException>(() => probX.GetYFromX(1.01d, Transform.NormalZ, Transform.None, ExtrapolationSides.Above));
            // Without extrapolation the same lookups hold the boundary ordinate.
            Assert.AreEqual(1d, probX.GetYFromX(-0.01d, Transform.NormalZ, Transform.None, ExtrapolationSides.None), 0d);
            Assert.AreEqual(3d, probX.GetYFromX(1.01d, Transform.NormalZ, Transform.None, ExtrapolationSides.None), 0d);
            // The y-axis lookup of GetXFromY has the same domain edge.
            var probY = new OrderedPairedData(new double[] { 1d, 2d, 3d }, new double[] { 0.2d, 0.5d, 0.8d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            Assert.Throws<ArgumentOutOfRangeException>(() => probY.GetXFromY(-0.01d, Transform.None, Transform.NormalZ, ExtrapolationSides.Below));

            // A negative lookup on a Logarithmic axis is outside the domain and answers NaN.
            var logs = new OrderedPairedData(new double[] { 1d, 10d, 100d }, new double[] { 2d, 20d, 200d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            Assert.IsTrue(double.IsNaN(logs.GetYFromX(-5d, Transform.Logarithmic, Transform.Logarithmic, ExtrapolationSides.Below)));
            // Lookups below the 1E-16 floor are treated as 1E-16, so zero and the floor answer
            // identically, and finitely.
            double atFloor = logs.GetYFromX(1E-16d, Transform.Logarithmic, Transform.Logarithmic, ExtrapolationSides.Below);
            double atZero = logs.GetYFromX(0d, Transform.Logarithmic, Transform.Logarithmic, ExtrapolationSides.Below);
            Assert.AreEqual(atFloor, atZero, 0d);
            Assert.IsTrue(atZero > 0d && atZero < 1E-12);
        }

        /// <summary>
        /// GetXFromY extrapolates on the y-range sides with the same semantics as GetYFromX.
        /// </summary>
        [TestMethod]
        public void Test_Extrapolation_GetXFromY()
        {
            var asc = new OrderedPairedData(new double[] { 1d, 2d, 4d, 8d }, new double[] { 10d, 20d, 40d, 80d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            Assert.AreEqual(0.5d, asc.GetXFromY(5d, Transform.None, Transform.None, ExtrapolationSides.Both), 1E-12);
            Assert.AreEqual(10d, asc.GetXFromY(100d, Transform.None, Transform.None, ExtrapolationSides.Both), 1E-12);
            Assert.AreEqual(1d, asc.GetXFromY(5d, Transform.None, Transform.None, ExtrapolationSides.Above), 0d);
            Assert.AreEqual(8d, asc.GetXFromY(100d, Transform.None, Transform.None, ExtrapolationSides.Below), 0d);
        }

        /// <summary>
        /// Plateau (non-strict) boundary segments extend at slope zero, which coincides with the
        /// endpoint hold, and a single-point table always holds regardless of the flags.
        /// </summary>
        [TestMethod]
        public void Test_Extrapolation_PlateauAndSinglePoint()
        {
            var plateau = new OrderedPairedData(new double[] { 1d, 2d, 3d, 4d }, new double[] { 5d, 5d, 10d, 10d }, true, SortOrder.Ascending, false, SortOrder.Ascending);
            Assert.AreEqual(5d, plateau.GetYFromX(0d, Transform.None, Transform.None, ExtrapolationSides.Both), 0d);
            Assert.AreEqual(10d, plateau.GetYFromX(6d, Transform.None, Transform.None, ExtrapolationSides.Both), 0d);

            var single = new OrderedPairedData(new double[] { 2d }, new double[] { 7d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            Assert.AreEqual(7d, single.GetYFromX(100d, Transform.None, Transform.None, ExtrapolationSides.Both), 0d);
            Assert.AreEqual(7d, single.GetYFromX(-100d, Transform.None, Transform.None, ExtrapolationSides.Both), 0d);
        }

        /// <summary>
        /// The list overloads match the scalar overload point-for-point under extrapolation.
        /// </summary>
        [TestMethod]
        public void Test_Extrapolation_ListOverloads_MatchScalar()
        {
            var asc = new OrderedPairedData(new double[] { 1d, 2d, 4d, 8d }, new double[] { 10d, 20d, 40d, 80d }, true, SortOrder.Ascending, true, SortOrder.Ascending);
            var xs = new double[] { 0.5d, 1d, 3d, 8d, 10d };
            var ys = asc.GetYFromX(xs, Transform.None, Transform.None, ExtrapolationSides.Both);
            for (int i = 0; i < xs.Length; i++)
            {
                Assert.AreEqual(asc.GetYFromX(xs[i], Transform.None, Transform.None, ExtrapolationSides.Both), ys[i], 0d);
            }

            var targets = new double[] { 5d, 10d, 30d, 80d, 100d };
            var backs = asc.GetXFromY(targets, Transform.None, Transform.None, ExtrapolationSides.Both);
            for (int i = 0; i < targets.Length; i++)
            {
                Assert.AreEqual(asc.GetXFromY(targets[i], Transform.None, Transform.None, ExtrapolationSides.Both), backs[i], 0d);
            }
        }

        /// <summary>
        /// A value of 1 under a NormalZ y-transform is the finite z of 1 - 1E-16, so a segment that starts there
        /// interpolates and extrapolates as any other. Here x = {1, 2, 3}, y = {1, 1, 0.5}: the last segment runs from
        /// z = 8.2095 to 0, and its extension to x = 4 ends at z = -8.2095.
        /// </summary>
        /// <remarks>Reference: mpmath at 40 digits, ncdf(8.209536151601387 / 2) and ncdf(-8.209536151601387).</remarks>
        [TestMethod]
        public void Test_NormalZValueOfOneInterpolatesAndExtrapolates()
        {
            var opd = new OrderedPairedData(new[] { 1d, 2d, 3d }, new[] { 1d, 1d, 0.5 }, true, SortOrder.Ascending, false, SortOrder.Descending);
            Assert.AreEqual(1.1102230246251565E-16, opd.GetYFromX(4d, Transform.None, Transform.NormalZ, ExtrapolationSides.Above), 1E-26);
            Assert.AreEqual(0.99997976396470978, opd.GetYFromX(2.5, Transform.None, Transform.NormalZ), 1E-14);
            Assert.AreEqual(1d, opd.GetYFromX(2d, Transform.None, Transform.NormalZ), 2E-16);
            Assert.AreEqual(0.5, opd.GetYFromX(3d, Transform.None, Transform.NormalZ), 1E-15);
        }

        /// <summary>
        /// The lookups and searches must return exactly what a direct evaluation over the same ordinates held in
        /// arrays returns: the same bits for every interpolated value and the same search start after every lookup.
        /// </summary>
        /// <remarks>
        /// The reference finds the segment with a linear scan (smart search) or with the sequential rule and its
        /// stored start (sequential search), then applies the interpolation formula in transform space. The tables are
        /// ascending and descending in each coordinate, with and without repeated values, of 1 to 257 ordinates; the
        /// lookups fall below, inside and above each table, on the ordinates themselves, in slow walks (correlated
        /// searches) and in jumps, for all nine transform pairs, with and without extrapolation.
        /// </remarks>
        [TestMethod]
        public void Test_LookupsMatchDirectEvaluation()
        {
            var transforms = new[] { Transform.None, Transform.Logarithmic, Transform.NormalZ };
            var sides = new[] { ExtrapolationSides.None, ExtrapolationSides.Both };
            var random = new Random(24680);
            foreach (int n in new[] { 1, 2, 3, 17, 257 })
            foreach (bool repeats in new[] { false, true })
            foreach (var orderX in new[] { SortOrder.Ascending, SortOrder.Descending })
            foreach (var orderY in new[] { SortOrder.Ascending, SortOrder.Descending })
            {
                var xs = MonotoneValues(random, n, orderX, repeats);
                var ys = MonotoneValues(random, n, orderY, repeats);
                foreach (bool smart in new[] { true, false })
                {
                    var opd = new OrderedPairedData(xs, ys, false, orderX, false, orderY) { UseSmartSearch = smart };
                    int xStart = 0, yStart = 0;
                    double walk = 0.01;
                    foreach (var xTransform in transforms)
                    foreach (var yTransform in transforms)
                    foreach (var side in sides)
                    {
                        for (int k = 0; k < 120; k++)
                        {
                            // Jumps, exact ordinates, and a slow walk across the unit interval.
                            double q = k % 5 == 0 ? 0.01 + 0.98 * random.NextDouble()
                                : k % 7 == 0 ? (k % 2 == 0 ? xs : ys)[random.Next(n)]
                                : (walk += 0.003) > 0.99 ? (walk = 0.01) : walk;

                            double expectedY = DirectLookup(xs, ys, q, xTransform, yTransform, orderX, side, smart, ref xStart);
                            double actualY = opd.GetYFromX(q, xTransform, yTransform, side);
                            Assert.AreEqual(BitConverter.DoubleToInt64Bits(expectedY), BitConverter.DoubleToInt64Bits(actualY),
                                $"GetYFromX({q:R}), n = {n}, {orderX}/{orderY}, {xTransform}/{yTransform}, {side}, smart = {smart}");
                            if (n > 1) Assert.AreEqual(xStart, opd.XSearchStart);

                            double expectedX = DirectLookup(ys, xs, q, yTransform, xTransform, orderY, side, smart, ref yStart);
                            double actualX = opd.GetXFromY(q, xTransform, yTransform, side);
                            Assert.AreEqual(BitConverter.DoubleToInt64Bits(expectedX), BitConverter.DoubleToInt64Bits(actualX),
                                $"GetXFromY({q:R}), n = {n}, {orderX}/{orderY}, {xTransform}/{yTransform}, {side}, smart = {smart}");
                            if (n > 1) Assert.AreEqual(yStart, opd.YSearchStart);
                        }
                    }

                    // The searches called directly, from every valid start.
                    for (int k = 0; k < 200 && n > 1; k++)
                    {
                        double q = k % 3 == 0 ? xs[random.Next(n)] : random.NextDouble();
                        int start = random.Next(n - 1);
                        Assert.AreEqual(LastAtOrBefore(xs, q, orderX), opd.BisectionSearchX(q));
                        Assert.AreEqual(LastAtOrBefore(ys, q, orderY), opd.BisectionSearchY(q));
                        opd.XSearchStart = start;
                        opd.YSearchStart = start;
                        Assert.AreEqual(LastAtOrBefore(xs, q, orderX), opd.HuntSearchX(q));
                        Assert.AreEqual(LastAtOrBefore(ys, q, orderY), opd.HuntSearchY(q));
                        Assert.AreEqual(SequentialRule(xs, q, orderX, start), opd.SequentialSearchX(q));
                        Assert.AreEqual(SequentialRule(ys, q, orderY, start), opd.SequentialSearchY(q));
                        Assert.AreEqual(BinaryRule(xs, q, orderX), opd.BinarySearchX(q));
                        Assert.AreEqual(BinaryRule(ys, q, orderY), opd.BinarySearchY(q));
                    }
                }
            }
        }

        /// <summary>
        /// The correlated-search window is Max(1, (int)Count^0.25) for the current number of ordinates, as the
        /// collection grows, shrinks, is cleared and is cloned.
        /// </summary>
        [TestMethod]
        public void Test_SearchWindowFollowsCount()
        {
            var opd = new OrderedPairedData(true, SortOrder.Ascending, true, SortOrder.Ascending);
            Assert.AreEqual(1, opd.SearchWindow);
            for (int i = 1; i <= 700; i++)
            {
                opd.Add(new Ordinate(i, i));
                Assert.AreEqual(Math.Max(1, (int)Math.Pow(opd.Count, 0.25)), opd.SearchWindow);
                Assert.AreEqual(opd.SearchWindow, opd.SearchWindow);
            }
            Assert.AreEqual(5, opd.SearchWindow);
            Assert.AreEqual(5, opd.CloneWithoutValidation().SearchWindow);
            Assert.AreEqual(5, opd.Clone().SearchWindow);
            opd.RemoveRange(100, 600);
            Assert.AreEqual(3, opd.SearchWindow);
            opd.RemoveAt(0);
            opd.Insert(0, new Ordinate(0.5, 0.5));
            Assert.AreEqual(Math.Max(1, (int)Math.Pow(opd.Count, 0.25)), opd.SearchWindow);
            opd.Clear();
            Assert.AreEqual(1, opd.SearchWindow);

            // A lookup between two searches sees the window of the size at that time.
            var grown = new OrderedPairedData(true, SortOrder.Ascending, true, SortOrder.Ascending);
            for (int i = 1; i <= 16; i++) grown.Add(new Ordinate(i, i));
            Assert.AreEqual(8.5, grown.GetYFromX(8.5), 0d);
            Assert.AreEqual(2, grown.SearchWindow);
            for (int i = 17; i <= 81; i++) grown.Add(new Ordinate(i, i));
            Assert.AreEqual(40.5, grown.GetYFromX(40.5), 0d);
            Assert.AreEqual(Math.Max(1, (int)Math.Pow(81, 0.25)), grown.SearchWindow);
        }

        /// <summary>
        /// An index outside the collection, from a search on an empty collection or from a search start left beyond
        /// a shortened collection, throws <see cref="ArgumentOutOfRangeException"/>.
        /// </summary>
        [TestMethod]
        public void Test_SearchOutsideCollectionThrowsArgumentOutOfRange()
        {
            var empty = new OrderedPairedData(true, SortOrder.Ascending, true, SortOrder.Ascending);
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => empty.SequentialSearchX(1d));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => empty.SequentialSearchY(1d));

            var opd = new OrderedPairedData(new[] { 1d, 2d, 3d, 4d }, new[] { 10d, 20d, 30d, 40d }, true, SortOrder.Ascending, true, SortOrder.Ascending)
            {
                UseSmartSearch = false,
                XSearchStart = 9,
                YSearchStart = -1
            };
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => opd.GetYFromX(2.5));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => opd.GetXFromY(25d));
        }

        /// <summary>
        /// Returns n values in (0.05, 0.95) in the given order, optionally with runs of repeated values.
        /// </summary>
        /// <param name="random">The random number generator.</param>
        /// <param name="n">The number of values.</param>
        /// <param name="order">The sort order of the values.</param>
        /// <param name="repeats">Whether about one value in five repeats its predecessor.</param>
        private static double[] MonotoneValues(Random random, int n, SortOrder order, bool repeats)
        {
            var steps = new double[n];
            double total = 0d;
            for (int i = 0; i < n; i++)
            {
                steps[i] = repeats && i > 0 && random.Next(5) == 0 ? 0d : 0.05 + random.NextDouble();
                total += steps[i];
            }
            var values = new double[n];
            double sum = 0d;
            for (int i = 0; i < n; i++)
            {
                sum += steps[i];
                values[i] = steps[i] == 0d && i > 0 ? values[i - 1] : 0.05 + 0.9 * sum / (total + 0.05);
            }
            if (order == SortOrder.Descending) Array.Reverse(values);
            return values;
        }

        /// <summary>
        /// Interpolates the value paired with a key, by direct evaluation over arrays.
        /// </summary>
        /// <param name="keys">The coordinate that is looked up.</param>
        /// <param name="values">The coordinate that is returned.</param>
        /// <param name="q">The key to look up.</param>
        /// <param name="keyTransform">The transform of the keys.</param>
        /// <param name="valueTransform">The transform of the values.</param>
        /// <param name="order">The sort order of the keys.</param>
        /// <param name="extrapolation">The sides on which a key outside the table extends the end segment.</param>
        /// <param name="smart">Whether the segment is the one a hunt or bisection search finds; otherwise the sequential rule applies.</param>
        /// <param name="start">The stored search start, updated when the lookup searches.</param>
        private static double DirectLookup(double[] keys, double[] values, double q, Transform keyTransform, Transform valueTransform,
            SortOrder order, ExtrapolationSides extrapolation, bool smart, ref int start)
        {
            int n = keys.Length;
            if (n == 1) return values[0];
            bool ascending = order == SortOrder.Ascending;
            if (ascending ? q <= keys[0] : q >= keys[0])
            {
                var side = ascending ? ExtrapolationSides.Below : ExtrapolationSides.Above;
                return (extrapolation & side) != 0 && q != keys[0] ? Segment(keys, values, q, 0, keyTransform, valueTransform) : values[0];
            }
            if (ascending ? q >= keys[n - 1] : q <= keys[n - 1])
            {
                var side = ascending ? ExtrapolationSides.Above : ExtrapolationSides.Below;
                return (extrapolation & side) != 0 && q != keys[n - 1] ? Segment(keys, values, q, n - 2, keyTransform, valueTransform) : values[n - 1];
            }
            start = smart ? LastAtOrBefore(keys, q, order) : SequentialRule(keys, q, order, start);
            return Segment(keys, values, q, start, keyTransform, valueTransform);
        }

        /// <summary>
        /// Evaluates the linear interpolation formula on one segment in transform space. A flat segment on a logarithmic
        /// scale returns its stored value.
        /// </summary>
        /// <param name="keys">The coordinate that is looked up.</param>
        /// <param name="values">The coordinate that is returned.</param>
        /// <param name="q">The key to look up.</param>
        /// <param name="i">The index of the segment start.</param>
        /// <param name="keyTransform">The transform of the keys.</param>
        /// <param name="valueTransform">The transform of the values.</param>
        private static double Segment(double[] keys, double[] values, double q, int i, Transform keyTransform, Transform valueTransform)
        {
            double a = Forward(q, keyTransform), a1 = Forward(keys[i], keyTransform), a2 = Forward(keys[i + 1], keyTransform);
            double b1 = Forward(values[i], valueTransform), b2 = Forward(values[i + 1], valueTransform);
            double b = (a2 - a1) == 0 ? b1 : b1 + (a - a1) / (a2 - a1) * (b2 - b1);
            if (valueTransform == Transform.Logarithmic && values[i] == values[i + 1]) return values[i];
            return valueTransform == Transform.Logarithmic ? Math.Pow(10d, b)
                : valueTransform == Transform.NormalZ ? Numerics.Distributions.Normal.StandardCDF(b) : b;
        }

        /// <summary>
        /// Applies a transform to a value.
        /// </summary>
        /// <param name="value">The value.</param>
        /// <param name="transform">The transform.</param>
        private static double Forward(double value, Transform transform)
        {
            return transform == Transform.Logarithmic ? Numerics.Tools.Log10(value)
                : transform == Transform.NormalZ ? Numerics.Distributions.Normal.StandardZ(value) : value;
        }

        /// <summary>
        /// Returns the last index, short of the final one, whose key is at or before q in the sort order; zero when there is none.
        /// </summary>
        /// <param name="keys">The keys.</param>
        /// <param name="q">The key to locate.</param>
        /// <param name="order">The sort order of the keys.</param>
        private static int LastAtOrBefore(double[] keys, double q, SortOrder order)
        {
            for (int i = keys.Length - 2; i > 0; i--)
                if ((q >= keys[i]) == (order == SortOrder.Ascending)) return i;
            return 0;
        }

        /// <summary>
        /// Returns the index the sequential search reports from a stored start.
        /// </summary>
        /// <param name="keys">The keys.</param>
        /// <param name="q">The key to locate.</param>
        /// <param name="order">The sort order of the keys.</param>
        /// <param name="start">The stored search start.</param>
        private static int SequentialRule(double[] keys, double q, SortOrder order, int start)
        {
            bool ascending = order == SortOrder.Ascending;
            int n = keys.Length;
            if (ascending ? q < keys[0] : q > keys[0]) return 0;
            if (ascending ? q > keys[n - 1] : q < keys[n - 1]) return n - 2;
            int from = (ascending ? q < keys[start] : q > keys[start]) ? 0 : start;
            for (int i = from; i < n; i++)
                if (ascending ? q <= keys[i] : q >= keys[i]) return i - 1;
            return from;
        }

        /// <summary>
        /// Returns the index the binary search reports: the index of a matching key, or the complement of the insertion index.
        /// </summary>
        /// <param name="keys">The keys.</param>
        /// <param name="q">The key to locate.</param>
        /// <param name="order">The sort order of the keys.</param>
        private static int BinaryRule(double[] keys, double q, SortOrder order)
        {
            int low = 0, high = keys.Length - 1;
            while (low <= high)
            {
                int middle = low + (high - low >> 1);
                if (keys[middle] == q) return middle;
                if ((keys[middle] < q) == (order == SortOrder.Ascending)) low = middle + 1;
                else high = middle - 1;
            }
            return ~low;
        }

        /// <summary>
        /// A flat segment on a logarithmic scale returns its stored ordinate in both directions of lookup and when it is
        /// extrapolated.
        /// </summary>
        [TestMethod]
        public void Test_FlatLogarithmicSegment_ReturnsTheStoredValue()
        {
            var random = new Numerics.Sampling.MersenneTwister(12345);
            for (int i = 0; i < 200; i++)
            {
                double value = 1000d * random.NextDouble();
                var flatY = new OrderedPairedData(new[] { 1d, 2d, 4d }, new[] { value, value, value }, true, SortOrder.Ascending, false, SortOrder.Ascending);
                Assert.AreEqual(value, flatY.GetYFromX(1.3d, Transform.None, Transform.Logarithmic), 0d);
                Assert.AreEqual(value, flatY.GetYFromX(5d, Transform.None, Transform.Logarithmic, ExtrapolationSides.Both), 0d);
                var flatX = new OrderedPairedData(new[] { value, value, value }, new[] { 1d, 2d, 4d }, false, SortOrder.Ascending, true, SortOrder.Ascending);
                Assert.AreEqual(value, flatX.GetXFromY(1.3d, Transform.Logarithmic, Transform.None), 0d);
            }
        }
    }
}
