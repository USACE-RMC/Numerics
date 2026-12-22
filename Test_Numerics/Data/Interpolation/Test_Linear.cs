using System;
using System.Collections.Generic;
using System.Linq;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Data;

namespace Data.Interpolation
{
    /// <summary>
    /// Unit tests for the Linear class. All interpolation values were validated with R's "approx( )" function
    /// and extrapolation values were validated with R's "approxExtrap( )" function on the "Hmisc" package.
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
    /// <b> References: </b>
    /// Harrell FE (2014): Hmisc: A package of miscellaneous R functions. Programs available from https://hbiostat.org/R/Hmisc/.
    /// </remarks>
    [TestClass]
    public class Test_Linear
    {
        /// <summary>
        /// Test the base class Interpolater's sequential search function
        /// </summary>
        [TestMethod]
        public void Test_Sequential()
        {
            var values = new double[1000];
            for (int i = 1; i <= 1000; i++)
                values[i - 1] = i;
            var LI = new Linear(values, values);
            var lo = LI.SequentialSearch(872.5d);
            Assert.AreEqual(871, lo);

            Array.Reverse(values);
            LI = new Linear(values, values, SortOrder.Descending);
            lo = LI.SequentialSearch(872.5);
            Assert.AreEqual(127, lo);
        }

        /// <summary>
        /// Test the base class Interpolater's bisection search function
        /// </summary>
        [TestMethod]
        public void Test_Bisection()
        {
            var values = new double[1000];
            for (int i = 1; i <= 1000; i++)
                values[i - 1] = i;
            var LI = new Linear(values, values);
            var lo = LI.BisectionSearch(872.5d);
            Assert.AreEqual(871, lo);

            Array.Reverse(values);
            LI = new Linear(values, values, SortOrder.Descending);
            lo = LI.BisectionSearch(872.5);
            Assert.AreEqual(127, lo);
        }

        /// <summary>
        /// Test the base class Interpolater's Hunt search function
        /// </summary>
        [TestMethod]
        public void Test_Hunt()
        {
            var values = new double[1000];
            for (int i = 1; i <= 1000; i++)
                values[i - 1] = i;
            var LI = new Linear(values, values);
            var lo = LI.HuntSearch(872.5d);
            Assert.AreEqual(871, lo);

            Array.Reverse(values);
            LI = new Linear(values, values, SortOrder.Descending);
            lo = LI.HuntSearch(872.5);
            Assert.AreEqual(127, lo);
        }

        /// <summary>
        /// Verify that correlated smart searches, which genuinely reach the hunt path, return the
        /// same interpolated values as cold bisection searches.
        /// </summary>
        /// <remarks>
        /// The correlated-search window scales as Count^0.25 (5 for this 1000-point table), so a sweep
        /// stepping about one index per query keeps the correlated flag set after the first call and the
        /// smart instance answers from the hunt path. The former Math.Min typo pinned the window to 1,
        /// which left the hunt branch effectively unreachable; hunt and bisection must return the same
        /// bracket, so the two instances must agree exactly.
        /// </remarks>
        [TestMethod]
        public void Test_SmartSearch_HuntPathMatchesColdBisection()
        {
            var values = new double[1000];
            for (int i = 1; i <= 1000; i++)
                values[i - 1] = i;

            var smart = new Linear(values, values);
            for (double x = 500.3; x <= 540.0; x += 1.7)
            {
                double huntValue = smart.Interpolate(x);
                double coldValue = new Linear(values, values).Interpolate(x);
                Assert.AreEqual(coldValue, huntValue, 0d);
            }
        }

        /// <summary>
        /// Test the most basic implementation of the linear class and its interpolation function with one value
        /// </summary>
        [TestMethod]
        public void Test_Lin()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            var LI = new Linear(XArray, YArray);
            double X = 75d;
            double Y = LI.Interpolate(X);
            Assert.AreEqual(150.0d, Y, 1E-6);
        }

        /// <summary>
        /// Test the most basic implementation of the linear class and its interpolation function with a list of values
        /// </summary>
        [TestMethod]
        public void Test_Lin_List1()
        {
            var XArray = new double[] { 50, 100, 150, 200, 250, 300 };
            var YArray = new double[] { 0.001, 0.01, 0.1, 0.7, 0.95, 0.99 };
            var LI = new Linear(XArray, YArray);
            var Xout = new double[] { 76, 80, 96, 162, 170, 216 };
            var trueYout = new double[] { 0.00568, 0.0064, 0.00928, 0.244, 0.34, 0.78 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y = LI.Interpolate(Xout[i]);
                Assert.AreEqual(trueYout[i], Y, 1E-6);
            }
        }

        /// <summary>
        /// Test the  all of the possible log transforms within the linear class and its interpolation function
        /// </summary>
        [TestMethod]
        public void Test_Log()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            double X = 75d;

            var LinLog = new Linear(XArray, YArray) { YTransform = Transform.Logarithmic };
            double Y1 = LinLog.Interpolate(X);
            Assert.AreEqual(141.42135623731d, Y1, 1E-6);

            var LogLin = new Linear(XArray, YArray) { XTransform = Transform.Logarithmic };
            double Y2 = LogLin.Interpolate(X);
            Assert.AreEqual(158.496250072116d, Y2, 1E-6);
;
            var LogLog = new Linear(XArray, YArray) { XTransform = Transform.Logarithmic, YTransform = Transform.Logarithmic };
            double Y3 = LogLog.Interpolate(X);
            Assert.AreEqual(150.0d, Y3, 1E-6);
        }

        /// <summary>
        /// Test the  all of the possible log transforms within the linear class and its interpolation function
        /// with a list of values
        /// </summary>
        [TestMethod]
        public void Test_Log_List()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            var Xout = new double[] { 76, 80, 96, 162, 170, 216 };

            var LinLog = new Linear(XArray, YArray) { YTransform = Transform.Logarithmic };
            var trueYout1 = new double[] { 143.3955, 151.5717, 189.2115, 321.4449, 336.5865, 429.6068 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y1 = LinLog.Interpolate(Xout[i]);
                Assert.AreEqual(trueYout1[i], Y1, 1E-4);
            }

            var LogLin = new Linear(XArray, YArray) { XTransform = Transform.Logarithmic };
            var trueYout2 = new double[] { 160.4071d, 167.8072d, 194.1106d, 326.7521d, 343.5075d, 434.4895d };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y = LogLin.Interpolate(Xout[i]);
                Assert.AreEqual(trueYout2[i], Y, 1E-4);
            }

            var LogLog = new Linear(XArray, YArray) { XTransform = Transform.Logarithmic, YTransform = Transform.Logarithmic };
            var trueYout3 = new double[] { 152, 160, 192, 324, 340, 432 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y = LogLog.Interpolate(Xout[i]);
                Assert.AreEqual(trueYout3[i], Y, 1E-6);
            }
        }

        /// <summary>
        /// Test the  all of the possible normal z transforms within the linear class and its interpolation function
        /// </summary>
        [TestMethod]
        public void Test_Z()
        {
            var XArray = new double[] { 0.05d, 0.1d, 0.15d, 0.2d, 0.25d };
            var YArray = new double[] { 0.1d, 0.2d, 0.3d, 0.4d, 0.5d };
            double X = 0.18d;

            var LinZ = new Linear(XArray, YArray) { YTransform = Transform.NormalZ };
            double Y1 = LinZ.Interpolate(X);
            Assert.AreEqual(0.358762529d, Y1, 1E-6);

            var ZLin = new Linear(XArray, YArray) { XTransform = Transform.NormalZ };
            double Y2 = ZLin.Interpolate(X);
            Assert.AreEqual(0.362146174d, Y2, 1E-6);

            var ZZ = new Linear(XArray, YArray) { XTransform = Transform.NormalZ, YTransform = Transform.NormalZ };
            double Y3 = ZZ.Interpolate(X);
            Assert.AreEqual(0.36093855992815d, Y3, 1E-6);
        }

        /// <summary>
        /// Test the  all of the possible normal z transforms within the linear class and its interpolation function
        /// with a list of values
        /// </summary>
        [TestMethod]
        public void Test_Z_R()
        {
            var XArray = new double[] { 0.05d, 0.1d, 0.15d, 0.2d, 0.25d };
            var YArray = new double[] { 0.001, 0.01, 0.7, 0.95, 0.99 };
            var Xout = new double[] { 0.07, 0.09, 0.12, 0.18, 0.21, 0.23 };

            var LinZ = new Linear(XArray, YArray) { YTransform = Transform.NormalZ };
            var trueYout1 = new double[] { 0.002679041, 0.006585261, 0.117801570, 0.884282862, 0.962556228, 0.980000061 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y = LinZ.Interpolate(Xout[i]);
                Assert.AreEqual(trueYout1[i], Y, 1E-6);
            }

            var ZLin = new Linear(XArray, YArray) { XTransform = Transform.NormalZ };
            var trueYout2 = new double[] { 0.005188150, 0.008533366, 0.309976505, 0.855365435, 0.958424502, 0.974597253 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y = ZLin.Interpolate(Xout[i]);
                Assert.AreEqual(trueYout2[i], Y, 1E-6);
            }

            var ZZ = new Linear(XArray, YArray) { XTransform = Transform.NormalZ, YTransform = Transform.NormalZ };
            var trueYout3 = new double[] { 0.003121301, 0.007126363, 0.138520808, 0.888903833, 0.963143032, 0.980487623 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y = ZZ.Interpolate(Xout[i]);
                Assert.AreEqual(trueYout3[i], Y, 1E-6);
            }
        }

        /// <summary>
        /// Test the linear class and its interpolation function with the arrays reversed
        /// </summary>
        [TestMethod]
        public void Test_RevLin()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            Array.Reverse(XArray);
            Array.Reverse(YArray);
            var LI = new Linear(XArray, YArray, SortOrder.Descending);
            double X = 75d;
            double Y = LI.Interpolate(X);
            Assert.AreEqual(150.0d, Y, 1E-6);
        }

        /// <summary>
        /// Test the linear class and its interpolation function with the arrays reversed and with all possible
        /// log transforms
        /// </summary>
        [TestMethod]
        public void Test_Rev_Log()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            Array.Reverse(XArray);
            Array.Reverse(YArray);
            double X = 75d;

            var LinLog = new Linear(XArray, YArray, SortOrder.Descending) { YTransform = Transform.Logarithmic };
            double Y1 = LinLog.Interpolate(X);
            Assert.AreEqual(141.42135623731d, Y1, 1E-6);

            var LogLin = new Linear(XArray, YArray, SortOrder.Descending) { XTransform = Transform.Logarithmic };
            double Y2 = LogLin.Interpolate(X);
            Assert.AreEqual(158.496250072116d, Y2, 1E-6);

            var LogLog = new Linear(XArray, YArray, SortOrder.Descending) { XTransform = Transform.Logarithmic, YTransform = Transform.Logarithmic };
            double Y3 = LogLog.Interpolate(X);
            Assert.AreEqual(150.0d, Y3, 1E-6);
        }

        /// <summary>
        /// Test the linear class and its interpolation function with the arrays reversed and with all possible
        /// normal z transforms
        /// </summary>
        [TestMethod]
        public void Test_Rev_Z()
        {
            var XArray = new double[] { 0.05d, 0.1d, 0.15d, 0.2d, 0.25d };
            var YArray = new double[] { 0.1d, 0.2d, 0.3d, 0.4d, 0.5d };
            Array.Reverse(XArray);
            Array.Reverse(YArray);
            double X = 0.18d;

            var LinZ = new Linear(XArray, YArray, SortOrder.Descending) { YTransform = Transform.NormalZ };
            double Y1 = LinZ.Interpolate(X);
            Assert.AreEqual(0.358762529d, Y1, 1E-6);

            var ZLin = new Linear(XArray, YArray, SortOrder.Descending) { XTransform = Transform.NormalZ };
            double Y2 = ZLin.Interpolate(X);
            Assert.AreEqual(0.362146174d, Y2, 1E-6);

            var ZZ = new Linear(XArray, YArray, SortOrder.Descending) { XTransform = Transform.NormalZ, YTransform = Transform.NormalZ };
            double Y3 = ZZ.Interpolate(X);
            Assert.AreEqual(0.36093855992815d, Y3, 1E-6);
        }

        /// <summary>
        /// Tests linear interpolation from list inputs.
        /// </summary>
        [TestMethod]
        public void Test_Lin_List()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            var LI = new Linear(XArray, YArray) { UseSmartSearch = true };

            int N = 10;
            double delta = (260 - 40) / ((double)N - 1);
            var xVals = new double[N];
            xVals[0] = 40;
            for (int i = 1; i < N; i++)
                xVals[i] = xVals[i - 1] + delta;

            var yVals = LI.Interpolate(xVals);
            var trueVals = new double[] { 100, 128.888888888889, 177.777777777778, 226.666666666667, 275.555555555556, 324.444444444444, 373.333333333333, 422.222222222222, 471.111111111111, 500 };
            for (int i = 1; i < N; i++)
                Assert.AreEqual(trueVals[i], yVals[i], 1E-6);
        }

        /// <summary>
        /// Test the extrapolate function with a list of values
        /// </summary>
        [TestMethod]
        public void Test_Extrapolate()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            var LI = new Linear(XArray, YArray);

            var Xout = new double[] { 300, 310, 350, 400, 440 };
            var trueYout = new double[] { 600, 620, 700, 800, 880 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y = LI.Extrapolate(Xout[i]);
                Assert.AreEqual(trueYout[i], Y, 1E-6);
            }
        }

        /// <summary>
        /// Test all of the possible log transforms within the linear class and its extrapolation function
        /// with a list of values
        /// </summary>
        [TestMethod]
        public void Test_Extrapolate_Log()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            var Xout = new double[] { 300, 310, 350, 400, 440 };

            var LogLin = new Linear(XArray, YArray) { XTransform = Transform.Logarithmic };
            var trueYout1 = new double[] { 581.7059, 596.4004, 650.7873, 710.6284, 753.3409 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y1 = LogLin.Extrapolate(Xout[i]);
                Assert.AreEqual(trueYout1[i], Y1, 1E-4);
            }

            var LinLog = new Linear(XArray, YArray) { YTransform = Transform.Logarithmic };
            var trueYout2 = new double[] { 625.0000,  653.5247,  781.2500,  976.5625, 1167.4225 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y2 = LinLog.Extrapolate(Xout[i]);
                Assert.AreEqual(trueYout2[i], Y2, 1E-4);
            }

            var LogLog = new Linear(XArray, YArray) { XTransform = Transform.Logarithmic, YTransform = Transform.Logarithmic };
            var trueYout3 = new double[] { 600, 620, 700, 800, 880 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y3 = LogLog.Extrapolate(Xout[i]);
                Assert.AreEqual(trueYout3[i], Y3, 1E-6);
            }
        }

        /// <summary>
        /// Test all of the possible normal z transforms within the linear class and its extrapolation function
        /// with a list of values
        /// </summary>
        [TestMethod]
        public void Test_Extrapolate_Z()
        {
            var XArray = new double[] { 0.05d, 0.1d, 0.15d, 0.2d, 0.25d };
            var YArray = new double[] { 0.1d, 0.2d, 0.3d, 0.4d, 0.5d };
            var Xout = new double[] { 0.3, 0.45, 0.5, 0.6, 0.77 };

            var ZLin = new Linear(XArray, YArray) { XTransform = Transform.NormalZ };
            var trueYout1 = new double[] { 0.5898031, 0.8283812, 0.9035683, 1.0551538, 1.3456435 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y1 = ZLin.Extrapolate(Xout[i]);
                Assert.AreEqual(trueYout1[i], Y1, 1E-6);
            }

            var LinZ = new Linear(XArray, YArray) { YTransform = Transform.NormalZ };
            var trueYout2 = new double[] { 0.6000000, 0.8445627, 0.8973751, 0.9619212, 0.9957908 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y2 = LinZ.Extrapolate(Xout[i]);
                Assert.AreEqual(trueYout2[i], Y2, 1E-6);
            }

            var ZZ = new Linear(XArray, YArray) { XTransform = Transform.NormalZ, YTransform = Transform.NormalZ };
            var trueYout3 = new double[] { 0.5899878, 0.7972798, 0.8467110, 0.9202071, 0.9839199 };
            for (int i = 0; i < Xout.Length; i++)
            {
                double Y3 = ZZ.Extrapolate(Xout[i]);
                Assert.AreEqual(trueYout3[i], Y3, 1E-6);
            }
        }

        /// <summary>
        /// The shallow clone shares the lists, keeps the settings, starts a fresh search and interpolates bit for bit like the source.
        /// </summary>
        [TestMethod]
        public void Test_ShallowClone()
        {
            var x = new double[] { 0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999 };
            var y = new double[] { 10, 50, 120, 300, 800, 1500, 4000 };
            foreach (var order in new[] { SortOrder.Ascending, SortOrder.Descending })
            {
                var xs = order == SortOrder.Ascending ? x : Enumerable.Reverse(x).ToArray();
                var ys = order == SortOrder.Ascending ? y : Enumerable.Reverse(y).ToArray();
                var source = new Linear(xs, ys, order) { XTransform = Transform.NormalZ, YTransform = Transform.Logarithmic, UseSmartSearch = false };
                source.Interpolate(0.95);
                var clone = source.ShallowClone();
                Assert.AreSame(source.XValues, clone.XValues);
                Assert.AreSame(source.YValues, clone.YValues);
                Assert.AreEqual(source.SortOrder, clone.SortOrder);
                Assert.AreEqual(source.XTransform, clone.XTransform);
                Assert.AreEqual(source.YTransform, clone.YTransform);
                Assert.AreEqual(source.UseSmartSearch, clone.UseSmartSearch);
                Assert.AreEqual(0, clone.SearchStart);

                var fresh = new Linear(xs, ys, order) { XTransform = Transform.NormalZ, YTransform = Transform.Logarithmic, UseSmartSearch = false };
                var rnd = new Random(12);
                for (int i = 0; i < 500; i++)
                {
                    // Includes points outside the table, which interpolation clamps and extrapolation extends.
                    double q = 0.0001 + rnd.NextDouble() * 0.9998;
                    Assert.AreEqual(BitConverter.DoubleToInt64Bits(fresh.Interpolate(q)), BitConverter.DoubleToInt64Bits(clone.Interpolate(q)));
                    Assert.AreEqual(BitConverter.DoubleToInt64Bits(fresh.Extrapolate(q)), BitConverter.DoubleToInt64Bits(clone.Extrapolate(q)));
                }
            }
        }

        /// <summary>
        /// The list overload of Extrapolate gives the same bits as the scalar method, inside and outside the data.
        /// </summary>
        /// <remarks>
        /// Values beyond the data match R Hmisc approxExtrap: 600, 620, 700, 800 and 880 above, 0 and -20 below.
        /// </remarks>
        [TestMethod]
        public void Test_Extrapolate_List()
        {
            var XArray = new double[] { 50d, 100d, 150d, 200d, 250d };
            var YArray = new double[] { 100d, 200d, 300d, 400d, 500d };
            var x = new double[] { 300, 310, 350, 400, 440, 75, 0, -10, 125 };
            var list = new Linear(XArray, YArray) { XTransform = Transform.Logarithmic }.Extrapolate(x);
            var scalar = new Linear(XArray, YArray) { XTransform = Transform.Logarithmic };
            for (int i = 0; i < x.Length; i++)
                Assert.AreEqual(BitConverter.DoubleToInt64Bits(scalar.Extrapolate(x[i])), BitConverter.DoubleToInt64Bits(list[i]));

            var linear = new Linear(XArray, YArray).Extrapolate(new[] { 300.0, 310, 350, 400, 440, 0, -10, 75 });
            var expected = new[] { 600.0, 620, 700, 800, 880, 0, -20, 150 };
            for (int i = 0; i < expected.Length; i++)
                Assert.AreEqual(expected[i], linear[i], 1e-10);

            var LI = new Linear(XArray, YArray);
            Assert.IsEmpty(LI.Extrapolate(new double[0]));
            Assert.Throws<ArgumentNullException>(() => LI.Extrapolate((System.Collections.Generic.IList<double>)null!));
        }

        /// <summary>
        /// A NormalZ y-transform with a table that reaches 1 uses the finite z of 1 - 1E-16 there: the node next to it
        /// keeps its own value, and the inside of the segment lies on a line in z.
        /// </summary>
        /// <remarks>Reference: mpmath at 40 digits, ncdf((ncdf⁻¹(0.7) + 8.209536151601387) / 2).</remarks>
        [TestMethod]
        public void Test_NormalZNodeNextToOne()
        {
            var linear = new Linear(new[] { 0d, 1d, 2d, 4d }, new[] { 0d, 0.2, 0.7, 1d }) { YTransform = Transform.NormalZ };
            Assert.AreEqual(0.7, linear.Interpolate(2d), 1E-15);
            Assert.AreEqual(0.99999370085075102, linear.Interpolate(3d), 1E-14);
            Assert.AreEqual(0.2, linear.Interpolate(1d), 1E-15);
        }

        /// <summary>
        /// An interpolater over arrays reads them directly; it must return exactly what the same values held in a
        /// list return, for the searches and for linear interpolation, in both sort orders and with repeated
        /// (correlated) and scattered (bisection) queries, inside and outside the table.
        /// </summary>
        [TestMethod]
        public void Test_ArrayAndListBackedAreIdentical()
        {
            var random = new Random(12345);
            var xs = new double[257];
            var ys = new double[257];
            double x = -3.0;
            for (int i = 0; i < xs.Length; i++)
            {
                x += 0.01 + random.NextDouble();
                xs[i] = x;
                ys[i] = Math.Sin(x) * 100.0 + random.NextDouble();
            }
            foreach (var order in new[] { SortOrder.Ascending, SortOrder.Descending })
            {
                var ax = (double[])xs.Clone();
                var ay = (double[])ys.Clone();
                if (order == SortOrder.Descending) { Array.Reverse(ax); Array.Reverse(ay); }
                var fromArrays = new Linear(ax, ay, order);
                var fromLists = new Linear(ax.ToList(), ay.ToList(), order);
                double lo = xs[0] - 5.0, hi = xs[xs.Length - 1] + 5.0;
                double walk = lo;
                for (int k = 0; k < 20000; k++)
                {
                    // Alternate a slow walk (hunt) with jumps (bisection), plus the exact knots.
                    double q = k % 7 == 0 ? lo + random.NextDouble() * (hi - lo)
                        : k % 11 == 0 ? ax[random.Next(ax.Length)]
                        : (walk += 0.05) > hi ? (walk = lo) : walk;
                    Assert.AreEqual(fromLists.BisectionSearch(q), fromArrays.BisectionSearch(q));
                    Assert.AreEqual(fromLists.HuntSearch(q), fromArrays.HuntSearch(q));
                    double a = fromArrays.Interpolate(q), b = fromLists.Interpolate(q);
                    Assert.AreEqual(BitConverter.DoubleToInt64Bits(b), BitConverter.DoubleToInt64Bits(a), $"x = {q:R}");
                }
            }
        }

        /// <summary>
        /// Array-backed and list-backed interpolaters agree bit for bit under every transform pair, for the spline
        /// and polynomial interpolaters, on a two-point table, and for queries that are not finite.
        /// </summary>
        [TestMethod]
        public void Test_ArrayAndListBackedAreIdentical_TransformsAndOtherInterpolaters()
        {
            var random = new Random(6789);
            var transforms = new[] { Transform.None, Transform.Logarithmic, Transform.NormalZ };
            foreach (int count in new[] { 2, 3, 64 })
            {
                // Values strictly inside (0, 1) are valid under every transform.
                var xs = new double[count];
                var ys = new double[count];
                for (int i = 0; i < count; i++)
                {
                    xs[i] = (i + 0.25 + 0.5 * random.NextDouble()) / count;
                    ys[i] = (i + 0.25 + 0.5 * random.NextDouble()) / count;
                }
                var queries = new List<double> { double.NaN, double.PositiveInfinity, double.NegativeInfinity, 0d, 1d, -1d, 2d };
                queries.AddRange(xs);
                for (int k = 0; k < 500; k++) queries.Add(-0.1 + 1.2 * random.NextDouble());

                foreach (var order in new[] { SortOrder.Ascending, SortOrder.Descending })
                {
                    var ax = (double[])xs.Clone();
                    var ay = (double[])ys.Clone();
                    if (order == SortOrder.Descending) { Array.Reverse(ax); Array.Reverse(ay); }

                    foreach (var xTransform in transforms)
                    {
                        foreach (var yTransform in transforms)
                        {
                            var fromArrays = new Linear(ax, ay, order) { XTransform = xTransform, YTransform = yTransform };
                            var fromLists = new Linear(ax.ToList(), ay.ToList(), order) { XTransform = xTransform, YTransform = yTransform };
                            foreach (double q in queries)
                            {
                                Assert.AreEqual(BitConverter.DoubleToInt64Bits(fromLists.Interpolate(q)), BitConverter.DoubleToInt64Bits(fromArrays.Interpolate(q)),
                                    $"Linear {count} {order} {xTransform}/{yTransform} x = {q:R}");
                                Assert.AreEqual(fromLists.SearchStart, fromArrays.SearchStart, $"search start after x = {q:R}");
                            }
                        }
                    }

                    if (count < 3) continue;
                    var splineArrays = new CubicSpline(ax, ay, order);
                    var splineLists = new CubicSpline(ax.ToList(), ay.ToList(), order);
                    var polynomialArrays = new Polynomial(2, ax, ay, order);
                    var polynomialLists = new Polynomial(2, ax.ToList(), ay.ToList(), order);
                    foreach (double q in queries)
                    {
                        if (double.IsNaN(q) || double.IsInfinity(q)) continue;
                        Assert.AreEqual(BitConverter.DoubleToInt64Bits(splineLists.Interpolate(q)), BitConverter.DoubleToInt64Bits(splineArrays.Interpolate(q)),
                            $"CubicSpline {count} {order} x = {q:R}");
                        Assert.AreEqual(BitConverter.DoubleToInt64Bits(polynomialLists.Interpolate(q)), BitConverter.DoubleToInt64Bits(polynomialArrays.Interpolate(q)),
                            $"Polynomial {count} {order} x = {q:R}");
                    }
                }
            }
        }

        /// <summary>
        /// An interval index outside the table is an error. Values held in arrays are read directly, so the error
        /// is the array's own; values held in another list raise the list's.
        /// </summary>
        [TestMethod]
        public void Test_BaseInterpolate_IndexOutsideTheTable_Throws()
        {
            var xs = new[] { 1d, 2d, 3d };
            var ys = new[] { 10d, 20d, 30d };
            var fromArrays = new Linear(xs, ys);
            var fromLists = new Linear(xs.ToList(), ys.ToList());

            Assert.ThrowsExactly<IndexOutOfRangeException>(() => fromArrays.BaseInterpolate(1.5, 2));
            Assert.ThrowsExactly<IndexOutOfRangeException>(() => fromArrays.BaseInterpolate(1.5, -1));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => fromLists.BaseInterpolate(1.5, 2));
            Assert.ThrowsExactly<ArgumentOutOfRangeException>(() => fromLists.BaseInterpolate(1.5, -1));

            // A value at or beyond an end of the table returns the end ordinate whatever the index.
            Assert.AreEqual(10d, fromArrays.BaseInterpolate(0d, 99), 0d);
            Assert.AreEqual(30d, fromLists.BaseInterpolate(4d, 99), 0d);
        }

        /// <summary>
        /// A search start outside the table is reset by the search. Array-backed and list-backed interpolaters agree
        /// on the interval found, the search start left behind and the interpolated value.
        /// </summary>
        [TestMethod]
        public void Test_ArrayAndListBackedAreIdentical_SearchStartOutsideTheTable()
        {
            var xs = new[] { 1d, 2d, 3d, 5d, 8d };
            var ys = new[] { 10d, 20d, 30d, 45d, 50d };
            foreach (var order in new[] { SortOrder.Ascending, SortOrder.Descending })
            {
                var ax = (double[])xs.Clone();
                var ay = (double[])ys.Clone();
                if (order == SortOrder.Descending) { Array.Reverse(ax); Array.Reverse(ay); }
                foreach (int start in new[] { -1, ax.Length - 1, ax.Length, ax.Length + 1, 1000 })
                {
                    foreach (double q in new[] { 0.5, 1d, 2.5, 4d, 8d, 9d })
                    {
                        var fromArrays = new Linear(ax, ay, order) { SearchStart = start };
                        var fromLists = new Linear(ax.ToList(), ay.ToList(), order) { SearchStart = start };
                        Assert.AreEqual(fromLists.HuntSearch(q), fromArrays.HuntSearch(q), $"hunt {order} start {start} x = {q}");
                        Assert.AreEqual(fromLists.SearchStart, fromArrays.SearchStart, $"start after hunt {order} start {start} x = {q}");

                        fromArrays.SearchStart = start;
                        fromLists.SearchStart = start;
                        Assert.AreEqual(BitConverter.DoubleToInt64Bits(fromLists.Interpolate(q)), BitConverter.DoubleToInt64Bits(fromArrays.Interpolate(q)),
                            $"value {order} start {start} x = {q}");
                        Assert.AreEqual(fromLists.SearchStart, fromArrays.SearchStart, $"start after value {order} start {start} x = {q}");
                    }
                }
            }
        }

        /// <summary>
        /// A flat segment on a logarithmic scale returns its stored value, inside the segment and beyond the table, rather
        /// than the value after a logarithm and a power, which can differ in the last digit. Values at or below the 1E-16
        /// floor of the logarithm still return that floor.
        /// </summary>
        [TestMethod]
        public void Test_FlatLogarithmicSegment_ReturnsTheStoredValue()
        {
            var random = new Numerics.Sampling.MersenneTwister(12345);
            for (int i = 0; i < 200; i++)
            {
                double value = 1000d * random.NextDouble();
                var linear = new Linear(new[] { 1d, 2d, 4d }, new[] { value, value, value }) { XTransform = Transform.Logarithmic, YTransform = Transform.Logarithmic };
                foreach (double x in new[] { 1.3d, 2d, 3.7d }) Assert.AreEqual(value, linear.Interpolate(x), 0d);
                foreach (double x in new[] { 0.5d, 5d }) Assert.AreEqual(value, linear.Extrapolate(x), 0d);
            }
            var floor = new Linear(new[] { 1d, 2d }, new[] { 0d, 0d }) { YTransform = Transform.Logarithmic };
            Assert.AreEqual(1E-16, floor.Interpolate(1.5d), 1E-30);
            Assert.AreEqual(double.NaN, new Linear(new[] { 1d, 2d }, new[] { 3d, 3d }) { YTransform = Transform.Logarithmic }.Interpolate(double.NaN));
        }
    }
}
