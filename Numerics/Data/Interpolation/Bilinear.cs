
using Numerics.Distributions;
using System;
using System.Collections.Generic;
using System.Linq;

namespace Numerics.Data
{

    /// <summary>
    /// A class for bilinear interpolation.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </para>
    /// <para>
    /// <b> Description: </b>
    /// This method interpolates functions of two variables using repeated linear interpolation. First linear 
    /// interpolation is performed in one direction, and then again in another. 
    /// </para>
    /// <para>
    /// Outside the table each coordinate is held at its nearest edge, so the nearest edge or corner value is returned, unless
    /// <see cref="X1Extrapolation"/> or <see cref="X2Extrapolation"/> asks for that side to be extrapolated. An extrapolated
    /// coordinate extends the boundary cells linearly in the transform spaces: every row or column is extended as
    /// <see cref="OrderedPairedData.GetYFromX(double, Transform, Transform, ExtrapolationSides)"/> extends a curve, and the
    /// result is interpolated across them. When both coordinates are extrapolated the extension is applied twice, and the
    /// order of the two does not matter.
    /// </para>
    /// <para>
    ///     Methods are designed to be compatible with the VBA Macro 'Interpolate Version 2.0.0' November 2017, USACE Risk Management Center
    /// </para>
    /// <para>
    /// <b> References: </b>
    /// <see href="https://en.wikipedia.org/wiki/Bilinear_interpolation"/>
    /// </para>
    /// </remarks>
   
    [Serializable]
    public class Bilinear
    {

        /// <summary>
        /// Construct new bilinear interpolation. 
        /// </summary>
        /// <param name="x1Values">Array of x1-values.</param>
        /// <param name="x2Values">Array of x2-values.</param>
        /// <param name="yValues">2-Column array of y-values; Yij = y(x1i, x2j). The first column is the same length as the x1 array, and the second column is the same length as the x2 array.</param>
        /// <param name="sortOrder">The sort order of the x1- and x2-values, either ascending or descending. Both need to have the same sort order. Default = Ascending. </param>
        public Bilinear(double[] x1Values, double[] x2Values, double[,] yValues, SortOrder sortOrder = SortOrder.Ascending)
        {
            // Validate 
            if (yValues.GetLength(0) != x1Values.Count())
            {
                throw new ArgumentOutOfRangeException(nameof(yValues), "The number of columns in the y-array must be the same length as the x1 array.");
            }

            if (yValues.GetLength(1) != x2Values.Count())
            {
                throw new ArgumentOutOfRangeException(nameof(yValues), "The number of rows in the y-array must be the same length as the x2 array.");
            }

            this.X1Values = x1Values;
            this.X2Values = x2Values;
            this.YValues = yValues;
            X1LI = new Linear(x1Values, x1Values, sortOrder);
            X2LI = new Linear(x2Values, x2Values, sortOrder);
            SortOrder = sortOrder;
        }

        private readonly Linear X1LI;
        private readonly Linear X2LI;
        private bool _useSmartSearch = true;

        /// <summary>
        /// The array of x1-values.
        /// </summary>
        public double[] X1Values { get; protected set; }

        /// <summary>
        /// The array of x2-values.
        /// </summary>
        public double[] X2Values { get; protected set; }

        /// <summary>
        /// The array of y-values.
        /// </summary>
        public double[,] YValues { get; protected set; }

        /// <summary>
        /// Determines whether to use a smart searching algorithm or just sequential search.
        /// </summary>
        public bool UseSmartSearch
        {
            get { return _useSmartSearch; }
            set
            {
                _useSmartSearch = value;
                X1LI.UseSmartSearch = value;
                X2LI.UseSmartSearch = value;
            }
        }

        /// <summary>
        /// The transform for the x1-values. Default = None.
        /// </summary>
        public Transform X1Transform { get; set; } = Transform.None;

        /// <summary>
        /// The transform for the x2-values. Default = None.
        /// </summary>
        public Transform X2Transform { get; set; } = Transform.None;

        /// <summary>
        /// The transform for the y-values. Default = None.
        /// </summary>
        public Transform YTransform { get; set; } = Transform.None;

        /// <summary>
        /// The sides of the x1-range on which an out-of-range value extends the table rather than taking the edge row. Default = None.
        /// </summary>
        /// <remarks>
        /// Sides are defined in value space regardless of the sort order: Below is beyond the minimum x1 and Above beyond the
        /// maximum. The extension is linear in the transform spaces, so it is unbounded without a y-transform: a caller that
        /// holds a bounded quantity such as a probability must clamp the result or use the NormalZ y-transform. The value must
        /// lie in the domain of the x1-transform: NormalZ throws outside the unit interval, and Logarithmic returns NaN for
        /// negative values and treats values below 1E-16 as 1E-16.
        /// </remarks>
        public ExtrapolationSides X1Extrapolation { get; set; } = ExtrapolationSides.None;

        /// <summary>
        /// The sides of the x2-range on which an out-of-range value extends the table rather than taking the edge column. Default = None.
        /// </summary>
        /// <remarks>The rules are those of <see cref="X1Extrapolation"/>, along the second coordinate.</remarks>
        public ExtrapolationSides X2Extrapolation { get; set; } = ExtrapolationSides.None;

        /// <summary>
        /// The sort order of the x1-values, either ascending or descending. Default = Ascending. 
        /// </summary>
        public SortOrder SortOrder { get; private set; } = SortOrder.Ascending;

        /// <summary>
        /// Given pairs of x1 and x2 values, returns an interpolated y-value for each pair.
        /// </summary>
        /// <param name="x1">The x1-values to interpolate.</param>
        /// <param name="x2">The x2-values to interpolate, one per x1-value.</param>
        /// <returns>One value per pair, each equal to <see cref="Interpolate(double, double)"/> at (x1[i], x2[i]).</returns>
        /// <exception cref="ArgumentNullException">Thrown when <paramref name="x1"/> or <paramref name="x2"/> is null.</exception>
        /// <exception cref="ArgumentException">Thrown when <paramref name="x1"/> and <paramref name="x2"/> differ in length.</exception>
        /// <remarks>
        /// The pairs are evaluated in order through the scalar method, so the searches see the same sequence of
        /// points and every value has the same bits as the scalar call.
        /// </remarks>
        public double[] Interpolate(IList<double> x1, IList<double> x2)
        {
            if (x1 == null) throw new ArgumentNullException(nameof(x1));
            if (x2 == null) throw new ArgumentNullException(nameof(x2));
            if (x1.Count != x2.Count)
                throw new ArgumentException("The x1 and x2 values must have the same length.", nameof(x2));
            var result = new double[x1.Count];
            for (int i = 0; i < x1.Count; i++)
                result[i] = Interpolate(x1[i], x2[i]);
            return result;
        }

        /// <summary>
        /// Given a value x1 and x2, returns an interpolated value for y. 
        /// </summary>
        /// <param name="x1">The x1-value to interpolate.</param>
        /// <param name="x2">The x2-value to interpolate.</param>
        /// <returns>The interpolated value; outside the table the edge value, or the extended value on a side that extrapolates.</returns>
        public virtual double Interpolate(double x1, double x2)
        {
            if ((X1Extrapolation | X2Extrapolation) != ExtrapolationSides.None)
            {
                bool extend1 = IsExtrapolated(x1, X1Values, X1Extrapolation), extend2 = IsExtrapolated(x2, X2Values, X2Extrapolation);
                if (extend1 || extend2) return Extrapolate(x1, x2, extend1, extend2);
            }

            // Handle edge cases where x1 and/or x2 are out of range. 
            // Both out of range
            if ((SortOrder == SortOrder.Ascending && x1 < X1Values[0] && x2 < X2Values[0]) ||
                (SortOrder == SortOrder.Descending && x1 > X1Values[0] && x2 > X2Values[0])) return YValues[0, 0]; // Top left
            if ((SortOrder == SortOrder.Ascending && x1 < X1Values[0] && x2 > X2Values[X2LI.Count - 1]) ||
                (SortOrder == SortOrder.Descending && x1 > X1Values[0] && x2 < X2Values[X2LI.Count - 1])) return YValues[0, X2LI.Count - 1]; // Top Right
            if ((SortOrder == SortOrder.Ascending && x1 > X1Values[X1LI.Count - 1] && x2 > X2Values[X2LI.Count - 1]) ||
                (SortOrder == SortOrder.Descending && x1 < X1Values[X1LI.Count - 1] && x2 < X2Values[X2LI.Count - 1])) return YValues[X1LI.Count - 1, X2LI.Count - 1]; // Bottom Right
            if ((SortOrder == SortOrder.Ascending && x1 > X1Values[X1LI.Count - 1] && x2 < X2Values[0]) ||
                (SortOrder == SortOrder.Descending && x1 < X1Values[X1LI.Count - 1] && x2 > X2Values[0])) return YValues[X1LI.Count - 1, 0]; // Bottom Left

            double y, t, u, x1i, x1ii, x2j, x2jj, yij, yiij, yiijj, yijj, x1lb, x1ub, x2lb, x2ub;        
            int i = X1LI.Search(x1);
            int j = X2LI.Search(x2);

            // Get x1 transform
            x1i = X1Values[i];
            x1ii = X1Values[i + 1];
            x1lb = X1Values[0];
            x1ub = X1Values[X1LI.Count - 1];
            if (X1Transform == Transform.Logarithmic)
            {
                x1 = Tools.Log10(x1);
                x1i = Tools.Log10(x1i);
                x1ii = Tools.Log10(x1ii);
                x1lb = Tools.Log10(x1lb);
                x1ub = Tools.Log10(x1ub);
            }
            else if (X1Transform == Transform.NormalZ)
            {
                x1 = Normal.StandardZ(x1);
                x1i = Normal.StandardZ(x1i);
                x1ii = Normal.StandardZ(x1ii);
                x1lb = Normal.StandardZ(x1lb);
                x1ub = Normal.StandardZ(x1ub);
            }

            // Get x2 transform
            x2j = X2Values[j];
            x2jj = X2Values[j + 1];
            x2lb = X2Values[0];
            x2ub = X2Values[X2LI.Count - 1];
            if (X2Transform == Transform.Logarithmic)
            {
                x2 = Tools.Log10(x2);
                x2j = Tools.Log10(x2j);
                x2jj = Tools.Log10(x2jj);
                x2lb = Tools.Log10(x2lb);
                x2ub = Tools.Log10(x2ub);
            }
            else if (X2Transform == Transform.NormalZ)
            {
                x2 = Normal.StandardZ(x2);
                x2j = Normal.StandardZ(x2j);
                x2jj = Normal.StandardZ(x2jj);
                x2lb = Normal.StandardZ(x2lb);
                x2ub = Normal.StandardZ(x2ub);
            }

            // Get y transform
            yij = YValues[i, j];
            yiij = YValues[i + 1, j];
            yiijj = YValues[i + 1, j + 1];
            yijj = YValues[i, j + 1];
            if (YTransform == Transform.Logarithmic)
            {
                yij = Tools.Log10(yij);
                yiij = Tools.Log10(yiij);
                yiijj = Tools.Log10(yiijj);
                yijj = Tools.Log10(yijj);
            }
            else if (YTransform == Transform.NormalZ)
            {
                yij = Normal.StandardZ(yij);
                yiij = Normal.StandardZ(yiij);
                yiijj = Normal.StandardZ(yiijj);
                yijj = Normal.StandardZ(yijj);
            }

            // Interpolate
            t = (x1 - x1i) / (x1ii - x1i);
            u = (x2 - x2j) / (x2jj - x2j);
            y = (1d - t) * (1d - u) * yij + t * (1d - u) * yiij + t * u * yiijj + (1d - t) * u * yijj;
            bool flat = YValues[i, j] == YValues[i + 1, j] && YValues[i, j] == YValues[i, j + 1] && YValues[i, j] == YValues[i + 1, j + 1];

            // x1 out of range - 1D linear interpolation
            if ((SortOrder == SortOrder.Ascending && x1 < x1lb) || 
                (SortOrder == SortOrder.Descending && x1 > x1lb)) y = yij + (x2 - x2j) / (x2jj - x2j) * (yijj - yij);
            if ((SortOrder == SortOrder.Ascending && x1 > x1ub) || 
                (SortOrder == SortOrder.Descending && x1 < x1ub)) y = yiij + (x2 - x2j) / (x2jj - x2j) * (yiijj - yiij);

            // x2 out of range - 1D linear interpolation
            if ((SortOrder == SortOrder.Ascending && x2 < x2lb) || 
                (SortOrder == SortOrder.Descending && x2 > x2lb)) y = yij + (x1 - x1i) / (x1ii - x1i) * (yiij - yij);
            if ((SortOrder == SortOrder.Ascending && x2 > x2ub) || 
                (SortOrder == SortOrder.Descending && x2 < x2ub)) y = yijj + (x1 - x1i) / (x1ii - x1i) * (yiijj - yijj);

            // Back transform y
            if (YTransform == Transform.Logarithmic)
            {
                y = flat ? OrderedPairedData.InverseLogarithm(y, YValues[i, j], YValues[i, j]) : Math.Pow(10d, y);
            }
            else if (YTransform == Transform.NormalZ)
            {
                y = Normal.StandardCDF(y);
            }

            return y;
        }

        /// <summary>
        /// Determines whether a coordinate lies beyond its range on a side that extrapolates.
        /// </summary>
        /// <param name="x">The coordinate.</param>
        /// <param name="values">The coordinate's table values.</param>
        /// <param name="sides">The sides that extrapolate.</param>
        /// <returns>True when the coordinate is extrapolated; false inside the range, at its ends and on a held side.</returns>
        private bool IsExtrapolated(double x, double[] values, ExtrapolationSides sides)
        {
            int last = values.Length - 1;
            double minimum = SortOrder == SortOrder.Ascending ? values[0] : values[last];
            double maximum = SortOrder == SortOrder.Ascending ? values[last] : values[0];
            return (x < minimum && (sides & ExtrapolationSides.Below) != 0) || (x > maximum && (sides & ExtrapolationSides.Above) != 0);
        }

        /// <summary>
        /// Evaluates the table where at least one coordinate is extrapolated. A coordinate that is not extrapolated is
        /// interpolated inside its range and held at its nearest edge outside it.
        /// </summary>
        /// <param name="x1">The x1-value.</param>
        /// <param name="x2">The x2-value.</param>
        /// <param name="extend1">Whether x1 is extrapolated.</param>
        /// <param name="extend2">Whether x2 is extrapolated.</param>
        /// <returns>The value of the extended table.</returns>
        private double Extrapolate(double x1, double x2, bool extend1, bool extend2)
        {
            int i = Locate(ref x1, X1Values, X1LI, extend1), j = Locate(ref x2, X2Values, X2LI, extend2);
            double t = Fraction(x1, X1Values[i], X1Values[i + 1], X1Transform);
            double u = Fraction(x2, X2Values[j], X2Values[j + 1], X2Transform);

            // Along x1 on both sides of the cell, then along x2
            double start = ToTransform(YValues[i, j], YTransform), end = ToTransform(YValues[i, j + 1], YTransform);
            start += t * (ToTransform(YValues[i + 1, j], YTransform) - start);
            end += t * (ToTransform(YValues[i + 1, j + 1], YTransform) - end);
            double y = start + u * (end - start);

            if (YTransform == Transform.Logarithmic)
            {
                bool flat = YValues[i, j] == YValues[i + 1, j] && YValues[i, j] == YValues[i, j + 1] && YValues[i, j] == YValues[i + 1, j + 1];
                return flat ? OrderedPairedData.InverseLogarithm(y, YValues[i, j], YValues[i, j]) : Math.Pow(10d, y);
            }
            return YTransform == Transform.NormalZ ? Normal.StandardCDF(y) : y;
        }

        /// <summary>
        /// Finds the cell of a coordinate: the boundary cell when the coordinate is extrapolated or held at an edge.
        /// </summary>
        /// <param name="x">The coordinate; replaced by the edge value when it is held there.</param>
        /// <param name="values">The coordinate's table values.</param>
        /// <param name="search">The interpolator that searches the values.</param>
        /// <param name="extend">Whether the coordinate is extrapolated.</param>
        /// <returns>The index of the first value of the cell.</returns>
        private int Locate(ref double x, double[] values, Linear search, bool extend)
        {
            int last = values.Length - 1;
            bool beforeFirst = SortOrder == SortOrder.Ascending ? x < values[0] : x > values[0];
            bool afterLast = SortOrder == SortOrder.Ascending ? x > values[last] : x < values[last];
            if (beforeFirst == false && afterLast == false) return search.Search(x);
            if (extend == false) x = beforeFirst ? values[0] : values[last];
            return beforeFirst ? 0 : last - 1;
        }

        /// <summary>
        /// Returns the place of a coordinate in a cell, in transform space: 0 at its first value and 1 at its second.
        /// </summary>
        /// <param name="x">The coordinate.</param>
        /// <param name="first">The first value of the cell.</param>
        /// <param name="second">The second value of the cell.</param>
        /// <param name="transform">The transform of the coordinate.</param>
        /// <returns>The place in the cell; below 0 or above 1 outside it.</returns>
        private static double Fraction(double x, double first, double second, Transform transform)
        {
            double start = ToTransform(first, transform);
            return (ToTransform(x, transform) - start) / (ToTransform(second, transform) - start);
        }

        /// <summary>
        /// Applies an interpolation transform to a value.
        /// </summary>
        /// <param name="value">The value.</param>
        /// <param name="transform">The transform.</param>
        /// <returns>The value in transform space.</returns>
        private static double ToTransform(double value, Transform transform)
        {
            if (transform == Transform.Logarithmic) return Tools.Log10(value);
            return transform == Transform.NormalZ ? Normal.StandardZ(value) : value;
        }
    }
}
