using System;
using System.Collections.Generic;

namespace Numerics.Data
{
    /// <summary>
    /// A base class for interpolation.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </para>
    /// <para>
    /// <b> Description: </b>
    /// Interpolation is an estimation method to find new data points within the range of a discrete set of known data points.
    /// </para>
    /// <b> References: </b>
    /// <see href="https://en.wikipedia.org/wiki/Interpolation"/>
    /// </remarks>
    [Serializable]
    public abstract class Interpolater
    {

        /// <summary>
        /// Construct a new interpolation class. 
        /// </summary>
        /// <param name="xValues">List of x-values. The x-Values must be monotonic, either increasing or decreasing.</param>
        /// <param name="yValues">List of y-values.</param>
        /// <param name="sortOrder">The sort order of the x-values, either ascending or descending. Default = Ascending. </param>
        public Interpolater(IList<double> xValues, IList<double> yValues, SortOrder sortOrder = SortOrder.Ascending)
        {
            Count = xValues.Count;

            // Validate 
            if (yValues.Count != Count) throw new ArgumentException("The x and y lists must be the same length.", nameof(xValues));
            if (Count < 2) throw new ArgumentException("The x list is too small. It must have at least 2 values.", nameof(xValues));
            for (int i = 1; i < xValues.Count; ++i)
            {
                if (xValues[i] == xValues[i - 1]) throw new ArgumentException("All x values should be unique.", nameof(xValues));
                if (sortOrder == SortOrder.Ascending && xValues[i] < xValues[i - 1]) throw new ArgumentException("The x values are not in ascending order.", nameof(xValues));
                if (sortOrder == SortOrder.Descending && xValues[i] > xValues[i - 1]) throw new ArgumentException("The x values are not in descending order.", nameof(xValues));
            }
            this.XValues = xValues;
            this.YValues = yValues;
            // Scale the correlated-search window with the table size (Numerical Recipes' N^0.25 hunt
            // heuristic). Math.Max keeps the window at least 1 and lets it grow with the table; a
            // window pinned to a constant starves the hunt path. See the remarks on deltaStart.
            deltaStart = Math.Max(1, (int)Math.Pow((double)Count, 0.25));
            SortOrder = sortOrder;

        }

        /// <summary>
        /// Constructs an interpolater over the lists of another one, without validation.
        /// </summary>
        /// <param name="source">The interpolater whose lists, sort order and search mode are shared.</param>
        /// <remarks>
        /// The new instance shares the source's x and y lists by reference and starts with a fresh search state
        /// (<see cref="SearchStart"/> = 0, uncorrelated), like a newly constructed interpolater.
        /// </remarks>
        protected Interpolater(Interpolater source)
        {
            Count = source.Count;
            XValues = source.XValues;
            YValues = source.YValues;
            deltaStart = source.deltaStart;
            SortOrder = source.SortOrder;
            UseSmartSearch = source.UseSmartSearch;
        }

        /// <summary>
        /// The size of the xy-value list.
        /// </summary>
        public int Count { get; private set; } = 0;

        /// <summary>
        /// Keeps track of the starting search location. 
        /// </summary>
        public int SearchStart { get; set; } = 0;

        /// <summary>
        /// The maximum distance between consecutive search results for which those searches are still
        /// treated as correlated, selecting the hunt search over bisection.
        /// </summary>
        /// <remarks>
        /// The constructor assigns <c>Math.Max(1, (int)Math.Pow(Count, 0.25))</c>, the Numerical
        /// Recipes N^0.25 hunt heuristic, so the window grows with the table size. The value affects
        /// only which search path runs (hunt and bisection return the same bracket for the same
        /// input), so it is a performance characteristic rather than a correctness one.
        /// <see cref="SearchStart"/> and <see cref="UseSmartSearch"/> are public and settable, so a
        /// consumer that wants different search behaviour can steer the search directly.
        /// </remarks>
        protected int deltaStart = 0;

        /// <summary>
        /// Determines which search method to use. If values are correlated, use the Hunt method. 
        /// </summary>
        protected bool correlated = false;

        /// <summary>
        /// Determines whether to use a smart searching algorithm or just sequential search.
        /// </summary>
        public bool UseSmartSearch { get; set; } = true;

        /// <summary>
        /// The array of x-values.
        /// </summary>
        public IList<double> XValues
        {
            get => _xValues;
            protected set { _xValues = value; XArray = value as double[]; }
        }

        /// <summary>
        /// The array of y-values.
        /// </summary>
        public IList<double> YValues
        {
            get => _yValues;
            protected set { _yValues = value; YArray = value as double[]; }
        }

        /// <summary>
        /// The x-values as given, an array or any other list.
        /// </summary>
        private IList<double> _xValues = null!;

        /// <summary>
        /// The y-values as given, an array or any other list.
        /// </summary>
        private IList<double> _yValues = null!;

        /// <summary>
        /// The x-values when they are held in an array, otherwise null.
        /// </summary>
        /// <remarks>
        /// The searches and <see cref="Linear"/> read an array directly instead of through <see cref="IList{T}"/>, which
        /// costs an interface call per element. The values read, and so the results, are the same.
        /// </remarks>
        internal double[]? XArray { get; private set; }

        /// <summary>
        /// The y-values when they are held in an array, otherwise null.
        /// </summary>
        internal double[]? YArray { get; private set; }

        /// <summary>
        /// The sort order of the x-values, either ascending or descending. Default = Ascending. 
        /// </summary>
        public SortOrder SortOrder { get; protected set; }

        /// <summary>
        /// Given a value x, returns an interpolated value.
        /// </summary>
        /// <param name="x">The value to interpolate.</param>
        /// <param name="index">The zero-based index of the lower bound of the interpolation interval.</param>
        /// <exception cref="IndexOutOfRangeException">
        /// Thrown when <paramref name="index"/> is not an interval of the table and the values are held in arrays.
        /// </exception>
        /// <exception cref="ArgumentOutOfRangeException">
        /// Thrown when <paramref name="index"/> is not an interval of the table and the values are held in another list.
        /// </exception>
        public abstract double BaseInterpolate(double x, int index);

        /// <summary>
        /// Given a list of x-values, returns an array of interpolated values.
        /// </summary>
        /// <param name="x">The list of values to interpolate.</param>
        public double[] Interpolate(IList<double> x)
        {
            var values = new double[x.Count];
            for (int i = 0; i < x.Count; i++)
                values[i] = Interpolate(x[i]);
            return values;
        }

        /// <summary>
        /// Given a value x, returns an interpolated value. 
        /// </summary>
        /// <param name="x">The value to interpolate.</param>
        public double Interpolate(double x)
        {        
            return BaseInterpolate(x, Search(x));
        }

        /// <summary>
        /// Search for the lower bound of the interpolation interval. This method updates whether the values being searched on repeated calls are correlated, 
        /// and saves search value for future use on the next call.  
        /// </summary>
        /// <param name="x">The value to search for.</param>
        /// <returns>
        /// The lower bound of the interpolation interval
        /// </returns>
        public int Search(double x)
        {
            int start = 0;
            if (UseSmartSearch)
            {
                start = correlated ? HuntSearch(x) : BisectionSearch(x);
            }
            else
            {
                start = SequentialSearch(x);
            }
            correlated = Math.Abs(start - SearchStart) > deltaStart ? false : true;
            SearchStart = start < 0 || start >= Count ? 0 : start;
            return start;
        }

        /// <summary>
        /// Searches for the lower bound of the location of a value using a sequential search method.
        /// </summary>
        /// <param name="x">The value to search for.</param>
        /// <returns>
        /// The lower bound of the location of a value
        /// </returns>
        public int SequentialSearch(double x)
        {
            int jl = SearchStart;
            if ((SortOrder == SortOrder.Ascending && x < XValues[0]) ||
                (SortOrder == SortOrder.Descending && x > XValues[0]))
            {
                return 0;
            }
            else if ((SortOrder == SortOrder.Ascending && x > XValues[Count - 1]) ||
                        (SortOrder == SortOrder.Descending && x < XValues[Count - 1]))
            {
                return Count - 2;
            }
            else if ((SortOrder == SortOrder.Ascending && x < XValues[SearchStart]) ||
                        (SortOrder == SortOrder.Descending && x > XValues[SearchStart]))
            {
                jl = 0;
            }
            for (int i = jl; i < Count; i++)
            {
                if ((SortOrder == SortOrder.Ascending && x <= XValues[i]) ||
                    (SortOrder == SortOrder.Descending && x >= XValues[i]))
                {               
                    jl = i - 1;
                    break;
                }
            }
            return jl;
        }

        /// <summary>
        /// Searches for the lower bound of the location of a value using a bisection search method.
        /// </summary>
        /// <param name="x">The value to search for.</param>
        /// <returns>
        /// The lower bound of the location of a value
        /// </returns>
        public int BisectionSearch(double x)
        {
            int ju = Count - 1, jm, jl = 0;
            bool ascnd = SortOrder == SortOrder.Ascending;
            double[]? xs = XArray;
            if (xs != null)
            {
                while (ju - jl > 1)
                {
                    jm = (ju + jl) >> 1;
                    if (x >= xs[jm] == ascnd)
                        jl = jm;
                    else
                        ju = jm;
                }
                return jl;
            }
            while (ju - jl > 1)
            {
                jm = (ju + jl) >> 1;
                if (x >= XValues[jm] == ascnd)
                    jl = jm;
                else
                    ju = jm;
            }
            return jl;
        }

        /// <summary>
        /// Searches for the lower bound of the location of a value using a hunt search method.
        /// </summary>
        /// <param name="x">The value to search for.</param>
        /// <returns>
        /// The lower bound of the location of a value
        /// </returns>
        public int HuntSearch(double x)
        {
            double[]? xs = XArray;
            if (xs != null) return HuntSearch(xs, x);
            int jl = SearchStart, jm, ju, inc = 1;
            bool ascnd = SortOrder == SortOrder.Ascending;
            if (jl < 0 || jl > Count - 1)
            {
                jl = 0;
                ju = Count - 1;
            }
            else
            {
                if (x >= XValues[jl] == ascnd)
                {
                    for (; ; )
                    {
                        ju = jl + inc;
                        if (ju >= Count - 1) { ju = Count - 1; break; }
                        else if (x < XValues[ju] == ascnd) break;
                        else
                        {
                            jl = ju;
                            inc += inc;
                        }
                    }
                }
                else
                {
                    ju = jl;
                    for (; ; )
                    {
                        jl = jl - inc;
                        if (jl <= 0) { jl = 0; break; }
                        else if (x >= XValues[jl] == ascnd) break;
                        else
                        {
                            ju = jl;
                            inc += inc;
                        }
                    }
                }
            }
            while (ju - jl > 1)
            {
                jm = (ju + jl) >> 1;
                if (x >= XValues[jm] == ascnd)
                    jl = jm;
                else
                    ju = jm;
            }
            return jl;
        }

        /// <summary>
        /// <see cref="HuntSearch(double)"/> over the x-values held in an array.
        /// </summary>
        /// <param name="xs">The x-values.</param>
        /// <param name="x">The value to search for.</param>
        /// <returns>The lower bound of the location of a value.</returns>
        private int HuntSearch(double[] xs, double x)
        {
            int jl = SearchStart, jm, ju, inc = 1;
            bool ascnd = SortOrder == SortOrder.Ascending;
            if (jl < 0 || jl > Count - 1)
            {
                jl = 0;
                ju = Count - 1;
            }
            else
            {
                if (x >= xs[jl] == ascnd)
                {
                    for (; ; )
                    {
                        ju = jl + inc;
                        if (ju >= Count - 1) { ju = Count - 1; break; }
                        else if (x < xs[ju] == ascnd) break;
                        else
                        {
                            jl = ju;
                            inc += inc;
                        }
                    }
                }
                else
                {
                    ju = jl;
                    for (; ; )
                    {
                        jl = jl - inc;
                        if (jl <= 0) { jl = 0; break; }
                        else if (x >= xs[jl] == ascnd) break;
                        else
                        {
                            ju = jl;
                            inc += inc;
                        }
                    }
                }
            }
            while (ju - jl > 1)
            {
                jm = (ju + jl) >> 1;
                if (x >= xs[jm] == ascnd)
                    jl = jm;
                else
                    ju = jm;
            }
            return jl;
        }

    }
}
