using System;
using System.Linq;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Data;

namespace Data.Interpolation
{
    /// <summary>
    /// Unit tests for the Bilinear class. The output values of the class were tested against
    /// R's "bilinear( )" function of the "akima" package.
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
    /// Akima H, Gebhardt A (2022). akima: Interpolation of Irregularly and Regularly Spaced Data. 
    /// R package version 0.6-3.4, https://CRAN.R-project.org/package=akima.
    /// </remarks>
    [TestClass]
    public class Test_Bilinear
    {
        /// <summary>
        /// Test the most basic implementation of the bilinear class and its interpolation function
        /// </summary>
        [TestMethod]
        public void Test_BiLinear()
        {
            var x1Array = new double[] { 100d, 200d, 300d, 400d, 500d };
            var x2Array = new double[] { 50d, 100d, 150d, 200d, 250d };
            var yArray = new double[5, 5];
            yArray[0, 0] = 850.36d;
            yArray[1, 0] = 865.39d;
            yArray[2, 0] = 867.27d;
            yArray[3, 0] = 869.71d;
            yArray[4, 0] = 871.84d;
            yArray[0, 1] = 868.45d;
            yArray[1, 1] = 878.66d;
            yArray[2, 1] = 880.47d;
            yArray[3, 1] = 881.91d;
            yArray[4, 1] = 883.19d;
            yArray[0, 2] = 896.71d;
            yArray[1, 2] = 901.2d;
            yArray[2, 2] = 901.92d;
            yArray[3, 2] = 902.4d;
            yArray[4, 2] = 903.22d;
            yArray[0, 3] = 914.78d;
            yArray[1, 3] = 918.54d;
            yArray[2, 3] = 919.14d;
            yArray[3, 3] = 919.9d;
            yArray[4, 3] = 920.18d;
            yArray[0, 4] = 928.87d;
            yArray[1, 4] = 929.46d;
            yArray[2, 4] = 929.54d;
            yArray[3, 4] = 929.62d;
            yArray[4, 4] = 929.68d;

            var bilinear = new Bilinear(x1Array, x2Array, yArray);
            double x1 = 350d;
            double x2 = 75d;
            double y = bilinear.Interpolate(x1, x2);
            Assert.AreEqual(874.84d, y, 1E-6);
        }

        /// <summary>
        /// Test all of the possible log transforms within the bilinear class and its interpolation function
        /// </summary>
        [TestMethod]
        public void Test_Log()
        {
            var x1Array = new double[] { 100d, 200d, 300d, 400d, 500d };
            var x2Array = new double[] { 50d, 100d, 150d, 200d, 250d };
            var yArray = new double[5, 5];
            yArray[0, 0] = 850.36d;
            yArray[1, 0] = 865.39d;
            yArray[2, 0] = 867.27d;
            yArray[3, 0] = 869.71d;
            yArray[4, 0] = 871.84d;
            yArray[0, 1] = 868.45d;
            yArray[1, 1] = 878.66d;
            yArray[2, 1] = 880.47d;
            yArray[3, 1] = 881.91d;
            yArray[4, 1] = 883.19d;
            yArray[0, 2] = 896.71d;
            yArray[1, 2] = 901.2d;
            yArray[2, 2] = 901.92d;
            yArray[3, 2] = 902.4d;
            yArray[4, 2] = 903.22d;
            yArray[0, 3] = 914.78d;
            yArray[1, 3] = 918.54d;
            yArray[2, 3] = 919.14d;
            yArray[3, 3] = 919.9d;
            yArray[4, 3] = 920.18d;
            yArray[0, 4] = 928.87d;
            yArray[1, 4] = 929.46d;
            yArray[2, 4] = 929.54d;
            yArray[3, 4] = 929.62d;
            yArray[4, 4] = 929.68d;

            double x1 = 350d;
            double x2 = 75d;

            var LogLinLin = new Bilinear(x1Array, x2Array, yArray) { X1Transform = Transform.Logarithmic };
            double y1 = LogLinLin.Interpolate(x1, x2);
            Assert.AreEqual(874.909523653025d, y1, 1E-6);

            var LinLogLin = new Bilinear(x1Array, x2Array, yArray) { X2Transform = Transform.Logarithmic };
            double y2 = LinLogLin.Interpolate(x1, x2);
            Assert.AreEqual(875.919023759159d, y2, 1E-6);

            var LinLinLog = new Bilinear(x1Array, x2Array, yArray) { YTransform = Transform.Logarithmic };
            double y3 = LinLinLog.Interpolate(x1, x2);
            Assert.AreEqual(874.8164, y3, 1E-4);

            var LinLogLog = new Bilinear(x1Array, x2Array, yArray) { X2Transform = Transform.Logarithmic, YTransform = Transform.Logarithmic };
            double y4 = LinLogLog.Interpolate(x1, x2);
            Assert.AreEqual(875.896104342695d, y4, 1E-6);

            var LogLogLin = new Bilinear(x1Array, x2Array, yArray) { X1Transform = Transform.Logarithmic, X2Transform = Transform.Logarithmic };
            double y5 = LogLogLin.Interpolate(x1, x2);
            Assert.AreEqual(875.9855, y5, 1E-4);

            var LogLinLog = new Bilinear(x1Array, x2Array, yArray) { X1Transform = Transform.Logarithmic, YTransform = Transform.Logarithmic };
            double y6 = LogLinLog.Interpolate(x1, x2);
            Assert.AreEqual(874.886, y6, 1E-4);

            var LogLogLog = new Bilinear(x1Array, x2Array, yArray) { X1Transform = Transform.Logarithmic, X2Transform = Transform.Logarithmic, YTransform = Transform.Logarithmic };
            double y7 = LogLogLog.Interpolate(x1, x2);
            Assert.AreEqual(875.962713889793d, y7, 1E-6);
        }


        /// <summary>
        /// Test all of the possible z variate transforms of x1 and x2 of the bilinear function
        /// </summary>
        [TestMethod]
        public void Test_Z_X()
        {
            var x1Array = new double[] { 0.7, 0.8, 0.88, 0.9, 0.99 };
            var x2Array = new double[] { 0.65, 0.78, 0.8, 0.86, 0.9 };
            var yArray = new double[5, 5];
            yArray[0, 0] = 850.36d;
            yArray[1, 0] = 865.39d;
            yArray[2, 0] = 867.27d;
            yArray[3, 0] = 869.71d;
            yArray[4, 0] = 871.84d;
            yArray[0, 1] = 868.45d;
            yArray[1, 1] = 878.66d;
            yArray[2, 1] = 880.47d;
            yArray[3, 1] = 881.91d;
            yArray[4, 1] = 883.19d;
            yArray[0, 2] = 896.71d;
            yArray[1, 2] = 901.2d;
            yArray[2, 2] = 901.92d;
            yArray[3, 2] = 902.4d;
            yArray[4, 2] = 903.22d;
            yArray[0, 3] = 914.78d;
            yArray[1, 3] = 918.54d;
            yArray[2, 3] = 919.14d;
            yArray[3, 3] = 919.9d;
            yArray[4, 3] = 920.18d;
            yArray[0, 4] = 928.87d;
            yArray[1, 4] = 929.46d;
            yArray[2, 4] = 929.54d;
            yArray[3, 4] = 929.62d;
            yArray[4, 4] = 929.68d;

            double x1 = 0.86d;
            double x2 = 0.79d;

            var ZLinLin = new Bilinear(x1Array, x2Array, yArray) { X1Transform = Transform.NormalZ };
            double y1 = ZLinLin.Interpolate(x1, x2);
            Assert.AreEqual(890.8358, y1, 1E-4);

            var LinZLin = new Bilinear(x1Array, x2Array, yArray) { X2Transform = Transform.NormalZ };
            double y2 = LinZLin.Interpolate(x1, x2);
            Assert.AreEqual(890.7267, y2, 1E-4);

            var ZZLin = new Bilinear(x1Array, x2Array, yArray) { X1Transform = Transform.NormalZ, X2Transform = Transform.NormalZ };
            double y3 = ZZLin.Interpolate(x1, x2);
            Assert.AreEqual(890.6835, y3, 1E-4);
        }

        /// <summary>
        /// Test all of the possible z variate transforms of y within the bilinear function
        /// </summary>
        [TestMethod]
        public void Test_Z_Y()
        {
            var x1Array = new double[] { 0.7, 0.8, 0.88, 0.9, 0.99 };
            var x2Array = new double[] { 0.65, 0.78, 0.8, 0.86, 0.9 };
            var yArray = new double[5, 5];
            yArray[0, 0] = 0.91468032d;
            yArray[1, 0] = 0.930847173d;
            yArray[2, 0] = 0.932869374d;
            yArray[3, 0] = 0.935493933d;
            yArray[4, 0] = 0.937785044d;
            yArray[0, 1] = 0.934138628d;
            yArray[1, 1] = 0.945120902d;
            yArray[2, 1] = 0.947067808d;
            yArray[3, 1] = 0.948616728d;
            yArray[4, 1] = 0.949993546d;
            yArray[0, 2] = 0.964536184d;
            yArray[1, 2] = 0.969365803d;
            yArray[2, 2] = 0.970140263d;
            yArray[3, 2] = 0.97065657;
            yArray[4, 2] = 0.971538594d;
            yArray[0, 3] = 0.98397298d;
            yArray[1, 3] = 0.988017382d;
            yArray[2, 3] = 0.988662766d;
            yArray[3, 3] = 0.989480251d;
            yArray[4, 3] = 0.98978143d;
            yArray[0, 4] = 0.999128732d;
            yArray[1, 4] = 0.999763359d;
            yArray[2, 4] = 0.999849411d;
            yArray[3, 4] = 0.999935462d;
            yArray[4, 4] = 0.999999999d;

            double x1 = 0.86d;
            double x2 = 0.79d;

            var LinLinZ = new Bilinear(x1Array, x2Array, yArray) { YTransform = Transform.NormalZ };
            double y1 = LinLinZ.Interpolate(x1, x2);
            Assert.AreEqual(0.9596228, y1, 1E-6);

            var LinZZ = new Bilinear(x1Array, x2Array, yArray) { X2Transform = Transform.NormalZ, YTransform = Transform.NormalZ };
            double y2 = LinZZ.Interpolate(x1, x2);
            Assert.AreEqual(0.95946, y2, 1E-6);

            var ZLinZ = new Bilinear(x1Array, x2Array, yArray) { X1Transform = Transform.NormalZ, YTransform = Transform.NormalZ };
            double y3 = ZLinZ.Interpolate(x1, x2);
            Assert.AreEqual(0.9595799, y3, 1E-6);

            var ZZZ = new Bilinear(x1Array, x2Array, yArray) { X1Transform = Transform.NormalZ, X2Transform = Transform.NormalZ, YTransform = Transform.NormalZ };
            double y4 = ZZZ.Interpolate(x1, x2);
            Assert.AreEqual(0.9594168, y4, 1E-6);
        }

        /// <summary>
        /// Test the edge case of the bilinear function
        /// </summary>
        [TestMethod]
        public void Test_BilinearEdgeCases()
        {
            var x1Array = new double[] { 100d, 200d, 300d, 400d, 500d };
            var x2Array = new double[] { 50d, 100d, 150d, 200d, 250d };
            var yArray = new double[5, 5];
            yArray[0, 0] = 850.36d;
            yArray[1, 0] = 865.39d;
            yArray[2, 0] = 867.27d;
            yArray[3, 0] = 869.71d;
            yArray[4, 0] = 871.84d;
            yArray[0, 1] = 868.45d;
            yArray[1, 1] = 878.66d;
            yArray[2, 1] = 880.47d;
            yArray[3, 1] = 881.91d;
            yArray[4, 1] = 883.19d;
            yArray[0, 2] = 896.71d;
            yArray[1, 2] = 901.2d;
            yArray[2, 2] = 901.92d;
            yArray[3, 2] = 902.4d;
            yArray[4, 2] = 903.22d;
            yArray[0, 3] = 914.78d;
            yArray[1, 3] = 918.54d;
            yArray[2, 3] = 919.14d;
            yArray[3, 3] = 919.9d;
            yArray[4, 3] = 920.18d;
            yArray[0, 4] = 928.87d;
            yArray[1, 4] = 929.46d;
            yArray[2, 4] = 929.54d;
            yArray[3, 4] = 929.62d;
            yArray[4, 4] = 929.68d;
            var bilinear = new Bilinear(x1Array, x2Array, yArray);

            // Ascending - Both out of range
            // Top left
            double x1 = 50;
            double x2 = 28;
            double y = bilinear.Interpolate(x1, x2);
            Assert.AreEqual(850.36, y, 1E-6);
            // Top Right
            x1 = 50;
            x2 = 300;
            y = bilinear.Interpolate(x1, x2);
            Assert.AreEqual(928.87, y, 1E-6);
            // Bottom Left
            x1 = 600;
            x2 = 25;
            y = bilinear.Interpolate(x1, x2);
            Assert.AreEqual(871.84, y, 1E-6);
            // Bottom Right
            x1 = 600;
            x2 = 300;
            y = bilinear.Interpolate(x1, x2);
            Assert.AreEqual(929.68, y, 1E-6);

            // Ascending - x1 out
            // Top
            x1 = 50;
            x2 = 75;
            y = bilinear.Interpolate(x1, x2);
            Assert.AreEqual(859.405, y, 1E-6);

            // Bottom
            x1 = 600;
            x2 = 225;
            y = bilinear.Interpolate(x1, x2);
            Assert.AreEqual(924.93, y, 1E-6);

            // Ascending - x2 out
            // Top
            x1 = 125;
            x2 = 25;
            y = bilinear.Interpolate(x1, x2);
            Assert.AreEqual(854.11750, y, 1E-6);
            // Bottom
            x1 = 450;
            x2 = 300;
            y = bilinear.Interpolate(x1, x2);
            Assert.AreEqual(929.65000, y, 1E-6);

        }

        /// <summary>
        /// Extends a small table by hand: at x1 = 120 the columns reach 50 and 100, so the value at x2 = 3 is 150. A side
        /// that does not extrapolate stays at its edge.
        /// </summary>
        [TestMethod]
        public void Test_Extrapolation_HandWorked()
        {
            Bilinear Table(ExtrapolationSides x1, ExtrapolationSides x2) => new Bilinear(new[] { 100d, 110d }, new[] { 1d, 2d }, new[,] { { 10d, 20d }, { 30d, 60d } }) { X1Extrapolation = x1, X2Extrapolation = x2 };

            var both = Table(ExtrapolationSides.Both, ExtrapolationSides.Both);
            Assert.AreEqual(50d, both.Interpolate(120d, 1d), 1E-12);
            Assert.AreEqual(100d, both.Interpolate(120d, 2d), 1E-12);
            Assert.AreEqual(75d, both.Interpolate(120d, 1.5), 1E-12);
            Assert.AreEqual(150d, both.Interpolate(120d, 3d), 1E-12);
            Assert.AreEqual(90d, both.Interpolate(110d, 3d), 1E-12);
            Assert.AreEqual(0d, both.Interpolate(95d, 1d), 1E-12);
            Assert.AreEqual(0d, both.Interpolate(95d, 0.5), 1E-12);

            // One direction only: the other coordinate is held at its edge
            Assert.AreEqual(100d, Table(ExtrapolationSides.Both, ExtrapolationSides.None).Interpolate(120d, 3d), 1E-12);
            Assert.AreEqual(90d, Table(ExtrapolationSides.None, ExtrapolationSides.Both).Interpolate(120d, 3d), 1E-12);

            // One side only
            var above = Table(ExtrapolationSides.Above, ExtrapolationSides.Below);
            Assert.AreEqual(50d, above.Interpolate(120d, 1d), 1E-12);
            Assert.AreEqual(10d, above.Interpolate(90d, 1d), 1E-12);
            Assert.AreEqual(60d, above.Interpolate(110d, 3d), 1E-12);
            Assert.AreEqual(0d, above.Interpolate(110d, 0d), 1E-12);
        }

        /// <summary>
        /// Along a row or column the extension is that of a curve: <see cref="OrderedPairedData"/> over the same values gives
        /// the same result for every transform pair and side, in both sort orders, and the list overload the same bits.
        /// </summary>
        [TestMethod]
        public void Test_Extrapolation_MatchesPairedDataAlongEachAxis()
        {
            var transforms = new[] { Transform.None, Transform.Logarithmic, Transform.NormalZ };
            var sides = new[] { ExtrapolationSides.None, ExtrapolationSides.Below, ExtrapolationSides.Above, ExtrapolationSides.Both };
            foreach (var order in new[] { SortOrder.Ascending, SortOrder.Descending })
            {
                double[] x1 = { 0.2, 0.3, 0.6 }, x2 = { 0.25, 0.5, 0.7, 0.8 };
                if (order == SortOrder.Descending) { Array.Reverse(x1); Array.Reverse(x2); }
                var y = new double[3, 4];
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 4; j++) y[i, j] = 0.1 + 0.5 * x1[i] + 0.3 * x2[j] * x2[j];
                foreach (var xt in transforms)
                    foreach (var yt in transforms)
                        foreach (var side in sides)
                        {
                            var table = new Bilinear(x1, x2, y, order) { X1Transform = xt, X2Transform = xt, YTransform = yt, X1Extrapolation = side, X2Extrapolation = side };
                            for (int j = 0; j < 4; j++)
                            {
                                var column = new OrderedPairedData(x1, new[] { y[0, j], y[1, j], y[2, j] }, true, order, false, SortOrder.None);
                                foreach (double x in new[] { 0.05, 0.2, 0.25, 0.6, 0.9 })
                                    Assert.AreEqual(column.GetYFromX(x, xt, yt, side), table.Interpolate(x, x2[j]), 1E-13, $"{order} {xt} {yt} {side} x1 {x} column {j}");
                            }
                            for (int i = 0; i < 3; i++)
                            {
                                var row = new OrderedPairedData(x2, new[] { y[i, 0], y[i, 1], y[i, 2], y[i, 3] }, true, order, false, SortOrder.None);
                                foreach (double x in new[] { 0.1, 0.25, 0.75, 0.8, 0.95 })
                                    Assert.AreEqual(row.GetYFromX(x, xt, yt, side), table.Interpolate(x1[i], x), 1E-13, $"{order} {xt} {yt} {side} x2 {x} row {i}");
                            }

                            // Both outside: the columns extended first, then the row they form
                            var edge = new OrderedPairedData(x2, new double[] { 0, 1, 2, 3 }.Select(j => new OrderedPairedData(x1, new[] { y[0, (int)j], y[1, (int)j], y[2, (int)j] }, true, order, false, SortOrder.None).GetYFromX(0.9, xt, yt, side)).ToArray(), true, order, false, SortOrder.None);
                            Assert.AreEqual(edge.GetYFromX(0.95, xt, yt, side), table.Interpolate(0.9, 0.95), 1E-12, $"{order} {xt} {yt} {side} corner");

                            var a = new[] { 0.05, 0.9, 0.3, 0.9 };
                            var b = new[] { 0.1, 0.5, 0.95, 0.95 };
                            var list = table.Interpolate(a, b);
                            for (int k = 0; k < a.Length; k++)
                                Assert.AreEqual(BitConverter.DoubleToInt64Bits(table.Interpolate(a[k], b[k])), BitConverter.DoubleToInt64Bits(list[k]));
                        }
            }
        }

        /// <summary>
        /// The extrapolation settings change nothing inside the table and at its edges: the same bits as without them. On a
        /// held side the value stays the edge value.
        /// </summary>
        [TestMethod]
        public void Test_Extrapolation_LeavesTheTableUnchanged()
        {
            var random = new Random(4711);
            double[] x1 = { 1d, 3d, 10d }, x2 = { 2d, 5d, 6d, 20d };
            var y = new double[3, 4];
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 4; j++) y[i, j] = 1d + 10d * random.NextDouble();
            foreach (var transform in new[] { Transform.None, Transform.Logarithmic })
            {
                var held = new Bilinear(x1, x2, y) { X1Transform = transform, X2Transform = transform, YTransform = transform };
                var extended = new Bilinear(x1, x2, y) { X1Transform = transform, X2Transform = transform, YTransform = transform, X1Extrapolation = ExtrapolationSides.Both, X2Extrapolation = ExtrapolationSides.Both };
                for (int k = 0; k < 500; k++)
                {
                    double a = k < 3 ? x1[k] : 1d + 9d * random.NextDouble(), b = k < 4 ? x2[k] : 2d + 18d * random.NextDouble();
                    Assert.AreEqual(BitConverter.DoubleToInt64Bits(held.Interpolate(a, b)), BitConverter.DoubleToInt64Bits(extended.Interpolate(a, b)));
                }
                var above = new Bilinear(x1, x2, y) { X1Transform = transform, X2Transform = transform, YTransform = transform, X1Extrapolation = ExtrapolationSides.Above };
                Assert.AreEqual(BitConverter.DoubleToInt64Bits(held.Interpolate(0.5, 4d)), BitConverter.DoubleToInt64Bits(above.Interpolate(0.5, 4d)));
                Assert.AreEqual(held.Interpolate(10d, 1d), above.Interpolate(10d, 1d), 0d);
            }
        }

        /// <summary>
        /// A value of 1 under the NormalZ y-transform is finite in z, so a table that reaches 1 gives a number at its own
        /// nodes, between two such nodes, beyond its edges and between a value below 1 and a 1.
        /// </summary>
        /// <remarks>Reference: mpmath at 40 digits, ncdf(8.209536151601387 / 2) for the point halfway between 0.5 and 1.</remarks>
        [TestMethod]
        public void Test_NormalZValuesOfOneStayFinite()
        {
            var table = new Bilinear(new[] { 100d, 110d, 120d }, new[] { 1d, 2d, 3d }, new[,] { { 0.01, 0.1, 0.5 }, { 0.1, 0.5, 1d }, { 0.5, 1d, 1d } }) { YTransform = Transform.NormalZ };
            foreach (double a in new[] { 90d, 100d, 105d, 110d, 115d, 120d, 130d })
                foreach (double b in new[] { 0d, 1d, 1.5, 2d, 2.5, 3d, 4d })
                    Assert.IsTrue(table.Interpolate(a, b) is >= 0d and <= 1d, $"({a}, {b})");
            Assert.AreEqual(0.5, table.Interpolate(110d, 2d), 1E-15);
            Assert.AreEqual(1d, table.Interpolate(130d, 2.5), 2E-16);
            Assert.AreEqual(0.99997976396470978, table.Interpolate(110d, 2.5), 1E-14);
            Assert.AreEqual(0.99997976396470978, table.Interpolate(130d, 1.5), 1E-14);
        }

        /// <summary>
        /// Verifies guarded logarithmic transforms for zero and sub-floor coordinates and ordinates.
        /// </summary>
        [TestMethod]
        public void Test_LogarithmicFloorMatchesLinearInterpolation()
        {
            var coordinates = new[] { 0d, 1E-15, 1d };
            var secondCoordinates = new[] { 0d, 1E-15, 1d };
            var values = new[,]
            {
                { 0d, 0d, 0d },
                { 1E-15, 1E-15, 1E-15 },
                { 1d, 1d, 1d }
            };
            var bilinear = new Bilinear(coordinates, secondCoordinates, values)
            {
                X1Transform = Transform.Logarithmic,
                X2Transform = Transform.Logarithmic,
                YTransform = Transform.Logarithmic
            };
            var linear = new Linear(coordinates, new[] { 0d, 1E-15, 1d })
            {
                XTransform = Transform.Logarithmic,
                YTransform = Transform.Logarithmic
            };

            double atZero = bilinear.Interpolate(0d, 0d);
            double belowFloor = bilinear.Interpolate(5E-17, 5E-17);
            Assert.IsFalse(double.IsNaN(atZero) || double.IsInfinity(atZero));
            Assert.IsFalse(double.IsNaN(belowFloor) || double.IsInfinity(belowFloor));
            Assert.AreEqual(linear.Interpolate(5E-17), belowFloor, 1E-28);
        }

        /// <summary>
        /// The list overload evaluates (x1[i], x2[i]) pairs with the same bits as the scalar method.
        /// </summary>
        /// <remarks>
        /// In-range values match scipy.interpolate.RegularGridInterpolator (linear): 874.84, 922.9125 and 873.718.
        /// </remarks>
        [TestMethod]
        public void Test_Interpolate_List()
        {
            var x1Array = new double[] { 100d, 200d, 300d, 400d, 500d };
            var x2Array = new double[] { 50d, 100d, 150d, 200d, 250d };
            var rows = new[]
            {
                new[] { 850.36, 868.45, 896.71, 914.78, 928.87 },
                new[] { 865.39, 878.66, 901.2, 918.54, 929.46 },
                new[] { 867.27, 880.47, 901.92, 919.14, 929.54 },
                new[] { 869.71, 881.91, 902.4, 919.9, 929.62 },
                new[] { 871.84, 883.19, 903.22, 920.18, 929.68 },
            };
            var yArray = new double[5, 5];
            for (int i = 0; i < 5; i++)
                for (int j = 0; j < 5; j++)
                    yArray[i, j] = rows[i][j];

            var x1 = new double[] { 350, 150, 480, 50, 600, 250, 450 };
            var x2 = new double[] { 75, 225, 60, 300, 25, 10, 400 };
            var list = new Bilinear(x1Array, x2Array, yArray).Interpolate(x1, x2);
            var scalar = new Bilinear(x1Array, x2Array, yArray);
            Assert.HasCount(x1.Length, list);
            for (int i = 0; i < x1.Length; i++)
                Assert.AreEqual(BitConverter.DoubleToInt64Bits(scalar.Interpolate(x1[i], x2[i])), BitConverter.DoubleToInt64Bits(list[i]));
            Assert.AreEqual(874.84, list[0], 1e-10);
            Assert.AreEqual(922.9125, list[1], 1e-10);
            Assert.AreEqual(873.718, list[2], 1e-10);

            var bilinear = new Bilinear(x1Array, x2Array, yArray);
            Assert.IsEmpty(bilinear.Interpolate(new double[0], new double[0]));
            Assert.Throws<ArgumentException>(() => bilinear.Interpolate(new double[] { 1, 2 }, new double[] { 1 }));
            Assert.Throws<ArgumentNullException>(() => bilinear.Interpolate(null!, new double[] { 1 }));
            Assert.Throws<ArgumentNullException>(() => bilinear.Interpolate(new double[] { 1 }, null!));
        }

        /// <summary>
        /// Inside the table, the interpolated value equals the bilinear formula applied to the four knots found by a
        /// search over the same values held in lists, bit for bit, in both sort orders.
        /// </summary>
        [TestMethod]
        public void Test_KnotsMatchAListBackedSearch()
        {
            var random = new Random(2468);
            var x1 = new double[9];
            var x2 = new double[7];
            for (int i = 0; i < x1.Length; i++) x1[i] = i + 0.25 + 0.5 * random.NextDouble();
            for (int j = 0; j < x2.Length; j++) x2[j] = 10d * j + 2.5 + 5d * random.NextDouble();
            var y = new double[x1.Length, x2.Length];
            for (int i = 0; i < x1.Length; i++)
                for (int j = 0; j < x2.Length; j++)
                    y[i, j] = 100d * random.NextDouble();

            foreach (var order in new[] { SortOrder.Ascending, SortOrder.Descending })
            {
                var a1 = (double[])x1.Clone();
                var a2 = (double[])x2.Clone();
                var ay = (double[,])y.Clone();
                if (order == SortOrder.Descending)
                {
                    Array.Reverse(a1);
                    Array.Reverse(a2);
                    for (int i = 0; i < x1.Length; i++)
                        for (int j = 0; j < x2.Length; j++)
                            ay[i, j] = y[x1.Length - 1 - i, x2.Length - 1 - j];
                }
                var bilinear = new Bilinear(a1, a2, ay, order);
                var search1 = new Linear(new System.Collections.Generic.List<double>(a1), new System.Collections.Generic.List<double>(a1), order);
                var search2 = new Linear(new System.Collections.Generic.List<double>(a2), new System.Collections.Generic.List<double>(a2), order);

                for (int k = 0; k < 2000; k++)
                {
                    double q1 = x1[0] + random.NextDouble() * (x1[x1.Length - 1] - x1[0]);
                    double q2 = x2[0] + random.NextDouble() * (x2[x2.Length - 1] - x2[0]);
                    int i = search1.Search(q1);
                    int j = search2.Search(q2);
                    double t = (q1 - a1[i]) / (a1[i + 1] - a1[i]);
                    double u = (q2 - a2[j]) / (a2[j + 1] - a2[j]);
                    double expected = (1d - t) * (1d - u) * ay[i, j] + t * (1d - u) * ay[i + 1, j] + t * u * ay[i + 1, j + 1] + (1d - t) * u * ay[i, j + 1];
                    Assert.AreEqual(BitConverter.DoubleToInt64Bits(expected), BitConverter.DoubleToInt64Bits(bilinear.Interpolate(q1, q2)), $"{order} ({q1:R}, {q2:R})");
                }
            }
        }

        /// <summary>
        /// A cell with four equal values on a logarithmic scale returns the stored value, inside the table, beyond a held
        /// edge, and beyond an extrapolated one.
        /// </summary>
        [TestMethod]
        public void Test_FlatLogarithmicCell_ReturnsTheStoredValue()
        {
            var random = new Numerics.Sampling.MersenneTwister(12345);
            for (int i = 0; i < 200; i++)
            {
                double value = 1000d * random.NextDouble();
                var table = new[,] { { value, value }, { value, value } };
                var bilinear = new Bilinear(new[] { 1d, 2d }, new[] { 10d, 20d }, table) { YTransform = Transform.Logarithmic };
                foreach (var (x1, x2) in new[] { (1.3d, 14d), (0.5d, 14d), (2.5d, 14d), (1.3d, 5d), (1.3d, 25d) })
                    Assert.AreEqual(value, bilinear.Interpolate(x1, x2), 0d, $"x1 = {x1}, x2 = {x2}");
                bilinear.X1Extrapolation = ExtrapolationSides.Both;
                Assert.AreEqual(value, bilinear.Interpolate(2.5d, 14d), 0d);
            }
        }
}
    }
