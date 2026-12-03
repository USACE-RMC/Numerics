using System;
using System.Collections;
using System.Collections.Generic;
using System.Collections.Specialized;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.Json;
using System.Text.Json.Serialization;
using System.Xml.Linq;
using Numerics.Distributions;
using Numerics.Utilities;

namespace Numerics.Data
{
    /// <summary>
    /// Class designed to store xy data that is ordered for both the x and y values. Here y is uncertain and represented 
    /// as a continuous distribution.
    /// </summary>
    /// <remarks>
    ///     <b> Authors:</b>
    ///     Woodrow Fields, USACE Risk Management Center, woodrow.l.fields@usace.army.mil
    /// <para>JSON serialization preserves ordinates and validation settings; validity is recomputed when reading.</para>
    /// </remarks> 
    [Serializable]
    [JsonConverter(typeof(UncertainOrderedPairedDataConverter))]
    public class UncertainOrderedPairedData : IList<UncertainOrdinate>, INotifyCollectionChanged
    {
        #region Members
        // 
        private List<UncertainOrdinate> _uncertainOrdinates;
        private bool _strictX;
        private bool _strictY;
        private SortOrder _orderX;
        private SortOrder _orderY;
        private bool _isValid = true;
        private bool _allowDifferentDistributionTypes = false;
        private double _validationTailProbability = double.NaN;
        private static readonly UnivariateDistributionConverter _jsonDistributionConverter = new UnivariateDistributionConverter();

        /// <summary>
        /// Gets or sets whether to allow different distribution types in the list. 
        /// </summary>
        public bool AllowDifferentDistributionTypes
        {
            get { return _allowDifferentDistributionTypes; }
            set
            {
                if (_allowDifferentDistributionTypes != value)
                {
                    _allowDifferentDistributionTypes = value;
                    Validate();
                }
            }
        }

        /// <summary>
        /// Gets or sets an additional tail probability p at which <see cref="Validate"/> also checks each pair of neighboring
        /// ordinates, at p and 1 - p. NaN (the default) adds no probes.
        /// </summary>
        /// <remarks>
        /// The standard test probes the lower percentile (1E-5, or 0.05 for PERT percentile distributions), the mean and
        /// the upper percentile. Set this when curves will be sampled deeper in the tails, for example p = 1E-12, so that
        /// a valid collection also gives monotone curves at those depths. Changing the value re-validates the collection.
        /// </remarks>
        /// <exception cref="ArgumentOutOfRangeException">Thrown when the value is not NaN and not in (0, 0.5).</exception>
        public double ValidationTailProbability
        {
            get { return _validationTailProbability; }
            set
            {
                UncertainOrdinate.ValidateTailProbability(value);
                if (_validationTailProbability.Equals(value)) return;
                _validationTailProbability = value;
                Validate();
            }
        }

        /// <summary>
        /// Determines if the list is valid. 
        /// </summary>
        public bool IsValid
        {
            get { return _isValid; }
        }

        /// <summary>
        /// Determines whether the sort order is strict on the X variable. 
        /// </summary>
        public bool StrictX
        {
            get { return _strictX; }
            set
            {
                if (_strictX != value)
                {
                    _strictX = value;
                    Validate();
                }
            }
        }

        /// <summary>
        /// Determines whether the sort order is strict on the Y variable. 
        /// </summary>
        public bool StrictY
        {
            get { return _strictY; }
            set
            {
                if (_strictY != value)
                {
                    _strictY = value;
                    Validate();
                }
            }
        }

        /// <summary>
        /// Gets or sets the sort order of the X variable. 
        /// </summary>
        public SortOrder OrderX
        {
            get { return _orderX; }
            set
            {
                if (_orderX != value)
                {
                    _orderX = value;
                    Validate();
                }
            }
        }

        /// <summary>
        /// Gets or sets the sort order of the Y variable. 
        /// </summary>
        public SortOrder OrderY
        {
            get { return _orderY; }
            set
            {
                if (_orderY != value)
                {
                    _orderY = value;
                    Validate();
                }
            }
        }

        /// <summary>
        /// Gets the univariate distribution type. 
        /// </summary>
        public UnivariateDistributionType Distribution { get; private set; }

        /// <summary>
        /// Gets the count of the number of UncertainOrdinates currently stored
        /// </summary>
        public int Count => _uncertainOrdinates.Count;

        /// <summary>
        /// Boolean that dictates if an object is read-only or can be modified
        /// </summary>
        public bool IsReadOnly => false;

        /// <summary>
        /// Boolean of whether or not to invoke anything on CollectionChanged
        /// </summary>
        public bool SuppressCollectionChanged { get; set; } = false;

        /// <summary>
        /// Handles the event of CollectionChanged
        /// </summary>
        public event NotifyCollectionChangedEventHandler? CollectionChanged;

        #endregion

        #region Construction

        /// <summary>
        /// Create empty instance of the uncertain ordered paired data class.
        /// </summary>
        /// <param name="strictOnX">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="xOrder">Order of the x values.</param>
        /// <param name="strictOnY">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="yOrder">Order of the y values.</param>
        /// <param name="distributionType">The distribution type of the y values</param>
        /// <param name="capacity"> Optional, capacity of the collection.</param>
        public UncertainOrderedPairedData(bool strictOnX, SortOrder xOrder, bool strictOnY, SortOrder yOrder, UnivariateDistributionType distributionType, int capacity = 0)
        {
            if (capacity > 0)
                _uncertainOrdinates = new List<UncertainOrdinate>(capacity);
            else
                _uncertainOrdinates = new List<UncertainOrdinate>();

            Distribution = distributionType;
            _strictX = strictOnX;
            _strictY = strictOnY;
            _orderX = xOrder;
            _orderY = yOrder;
        }

        /// <summary>
        /// Create an instance of the uncertain ordered paired data class with defined uncertain ordinate data.
        /// </summary>
        /// <param name="xData">Uncertain ordinate x values.</param>
        /// <param name="yData">Uncertain ordinate y values.</param>
        /// <param name="strictOnX">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="xOrder">Order of the x values.</param>
        /// <param name="strictOnY">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="yOrder">Order of the y values.</param>
        /// <param name="distributionType">The distribution type of the y values</param>
        public UncertainOrderedPairedData(IList<double> xData, IList<UnivariateDistributionBase> yData, bool strictOnX, SortOrder xOrder, bool strictOnY, SortOrder yOrder, UnivariateDistributionType distributionType)
        {
            if (xData.Count != yData.Count)
                throw new Exception("Number of X values and Y values must be the same.");
            Distribution = distributionType;
            _strictX = strictOnX;
            _strictY = strictOnY;
            _orderX = xOrder;
            _orderY = yOrder;
            _uncertainOrdinates = new List<UncertainOrdinate>(xData.Count);
            for (int i = 0; i < xData.Count; i++)
                _uncertainOrdinates.Add(new UncertainOrdinate(xData[i], yData[i].Clone()));
            Validate();
        }

        /// <summary>
        /// Create an instance of the uncertain ordered paired data class with defined uncertain ordinate data.
        /// </summary>
        /// <param name="data">Uncertain ordinate values.</param>
        /// <param name="strictOnX">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="xOrder">Order of the x values.</param>
        /// <param name="strictOnY">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="yOrder">Order of the y values.</param>
        /// <param name="distributionType">The distribution type of the y values</param>
        public UncertainOrderedPairedData(IList<UncertainOrdinate> data, bool strictOnX, SortOrder xOrder, bool strictOnY, SortOrder yOrder, UnivariateDistributionType distributionType)
        {
            Distribution = distributionType;
            _strictX = strictOnX;
            _strictY = strictOnY;
            _orderX = xOrder;
            _orderY = yOrder;
            _uncertainOrdinates = new List<UncertainOrdinate>(data.Count);
            for (int i = 0; i < data.Count; i++)
            {
                var y = data[i].Y;
                if (y is not null)
                    _uncertainOrdinates.Add(new UncertainOrdinate(data[i].X, y.Clone()));
                else
                    _uncertainOrdinates.Add(data[i]);
            }
            Validate();
        }

        /// <summary>
        /// Helper function for the Clone() method that creates an instance of the uncertain ordered paired data class with defined uncertain ordinate data.
        /// </summary>
        /// <param name="data">Uncertain ordinate values.</param>
        /// <param name="strictOnX">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="xOrder">Order of the x values.</param>
        /// <param name="strictOnY">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="yOrder">Order of the y values.</param>
        /// <param name="distributionType">The distribution type of the y values</param>
        /// <param name="dataValid">Boolean of if the data is valid.</param>
        private UncertainOrderedPairedData(IList<UncertainOrdinate> data, bool strictOnX, SortOrder xOrder, bool strictOnY, SortOrder yOrder, UnivariateDistributionType distributionType, bool dataValid)
        {
            Distribution = distributionType;
            _strictX = strictOnX;
            _strictY = strictOnY;
            _orderX = xOrder;
            _orderY = yOrder;
            _uncertainOrdinates = new List<UncertainOrdinate>(data.Count);
            for (int i = 0; i < data.Count; i++)
            {
                var y = data[i].Y;
                if (y is not null)
                    _uncertainOrdinates.Add(new UncertainOrdinate(data[i].X, y.Clone()));
                else
                    _uncertainOrdinates.Add(data[i]);
            }

            _isValid = dataValid;
        }

        /// <summary>
        /// Create a new instance of the uncertain ordered paired data class from an XElement XML object.
        /// </summary>
        /// <param name="el">The XElement the UncertainOrderPairedData object is being created from.</param>
        public UncertainOrderedPairedData(XElement el)
        {
            // Get Order
            var xStrictAttr = el.Attribute("X_Strict");
            if (xStrictAttr != null)
                bool.TryParse(xStrictAttr.Value, out _strictX);
            var yStrictAttr = el.Attribute("Y_Strict");
            if (yStrictAttr != null)
                bool.TryParse(yStrictAttr.Value, out _strictY);
            // Get Strictness
            var xOrderAttr = el.Attribute("X_Order");
            if (xOrderAttr != null)
                Enum.TryParse(xOrderAttr.Value, out _orderX);
            var yOrderAttr = el.Attribute("Y_Order");
            if (yOrderAttr != null)
                Enum.TryParse(yOrderAttr.Value, out _orderY);
            // Distribution type
            Distribution = UnivariateDistributionType.Deterministic;
            var distributionAttr = el.Attribute("Distribution");
            if (distributionAttr != null)
            {
                var argresult = Distribution;
                Enum.TryParse(distributionAttr.Value, out argresult);
                Distribution = argresult;
            }
            // Optional tail probe, written only when set
            var tailAttr = el.Attribute(nameof(ValidationTailProbability));
            if (tailAttr != null && double.TryParse(tailAttr.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out double tail))
            {
                UncertainOrdinate.ValidateTailProbability(tail);
                _validationTailProbability = tail;
            }

            var allowDiffAttr = el.Attribute(nameof(AllowDifferentDistributionTypes));
            if (allowDiffAttr != null)
            {
                bool.TryParse(allowDiffAttr.Value, out _allowDifferentDistributionTypes);
                // Get Ordinates
                var curveEl = el.Element("Ordinates");
                _uncertainOrdinates = new List<UncertainOrdinate>();
                if (curveEl != null)
                {
                    foreach (XElement ord in curveEl.Elements(nameof(UncertainOrdinate)))
                        _uncertainOrdinates.Add(new UncertainOrdinate(ord));
                }
            }
            else
            {
                var curveEl = el.Element("Ordinates");
                var xData = new List<double>();
                var yData = new List<UnivariateDistributionBase>();
                if (curveEl != null)
                {
                    foreach (XElement o in curveEl.Elements("Ordinate"))
                    {
                        var xAttr = o.Attribute("X");
                        double xout = 0d;
                        if (xAttr != null)
                            double.TryParse(xAttr.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out xout);
                        xData.Add(xout);
                        var dist = UnivariateDistributionFactory.CreateDistribution(Distribution);
                        var props = dist.GetParameterPropertyNames;
                        var paramVals = new double[(props.Count())];
                        for (int i = 0; i < props.Count(); i++)
                        {
                            var propAttr = o.Attribute(props[i]);
                            if (propAttr != null)
                                double.TryParse(propAttr.Value, NumberStyles.Any, CultureInfo.InvariantCulture, out paramVals[i]);
                        }

                        dist.SetParameters(paramVals);
                        yData.Add(dist);
                    }
                }
                // 
                _uncertainOrdinates = new List<UncertainOrdinate>();
                for (int i = 0; i < xData.Count; i++)
                    _uncertainOrdinates.Add(new UncertainOrdinate(xData[i], yData[i].Clone()));
            }

            Validate();
        }

        #endregion

        #region Methods

        /// <summary>
        /// Resets the event handling of the CollectionChanged event
        /// </summary>
        public void RaiseCollectionChangedReset()
        {
            CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Reset));
        }

        /// <summary>
        /// This function samples a curve using the probability axis of the continuous distribution in the Y value for each x ordinate, which will result in a new paired data curve.
        /// </summary>
        /// <param name="probability">A value between 0 and 1 representing the value to sample from each y continuous distribution</param>
        /// <returns>A sampled curve provided as an OrderedPairedData object.</returns>
        public OrderedPairedData CurveSample(double probability)
        {
            if (probability < 0d)
                probability = 0d;
            if (probability > 1d)
                probability = 1d;
            var result = new Ordinate[_uncertainOrdinates.Count];
            for (int i = 0; i < _uncertainOrdinates.Count; i++)
                result[i] = _uncertainOrdinates[i].GetOrdinate(probability);
            return new OrderedPairedData(result, StrictX, OrderX, StrictY, OrderY);
        }

        /// <summary>
        /// This function samples a curve using the mean of the Y value for each x ordinate, which will result in a new paired data curve.
        /// </summary>
        /// <returns>A sampled curve provided as an OrderedPairedData object.</returns>
        public OrderedPairedData CurveSample()
        {
            var result = new Ordinate[_uncertainOrdinates.Count];
            for (int i = 0; i < _uncertainOrdinates.Count; i++)
                result[i] = _uncertainOrdinates[i].GetOrdinate();
            return new OrderedPairedData(result, StrictX, OrderX, StrictY, OrderY);
        }

        /// <summary>
        /// Creates a deep clone of the object to a new object.
        /// </summary>
        /// <returns>Deep clone of target UncertainOrderedPairedData collection.</returns>
        public UncertainOrderedPairedData Clone()
        {
            var clone = new UncertainOrderedPairedData(_uncertainOrdinates, StrictX, OrderX, StrictY, OrderY, Distribution, _isValid);
            clone._validationTailProbability = _validationTailProbability;
            clone._allowDifferentDistributionTypes = _allowDifferentDistributionTypes;
            return clone;
        }

        /// <summary>
        /// Method to determine validity of all ordinates in the collection.
        /// </summary>
        /// <remarks>
        /// Does nothing while <see cref="SuppressCollectionChanged"/> is true, so <see cref="IsValid"/> keeps its previous
        /// value through suppressed edits; call this method after clearing the flag. Each pair of neighboring ordinates is
        /// checked at the lower (1E-5), mean and upper (1 - 1E-5) curves (0.05 and 0.95 for PERT percentile distributions),
        /// so curves sampled deeper in the tails are not covered.
        /// </remarks>
        public void Validate()
        {
            if (SuppressCollectionChanged == true) return;
            _isValid = true; // innocent until proven guilty
            for (int i = 0; i < _uncertainOrdinates.Count; i++)
            {
                if (OrdinateValid(i, false) == false)
                {
                    _isValid = false;
                    return;
                }
            }
        }

        /// <summary>
        /// Determines the validity of a specific ordinate at a specified index.
        /// </summary>
        /// <param name="index">The index of ordinate item.</param>
        /// <param name="lookBackward">Optional parameter to also look backward when determining validity of the ordinate. This parameter is included as an 
        /// optimization for situations where looking at the previous ordinate is not required.</param>
        /// <returns>A boolean that indicates if the ordinate at the specified index is valid or not within the dataset.</returns>
        private bool OrdinateValid(int index, bool lookBackward = true)
        {
            if (index < 0 || index > _uncertainOrdinates.Count - 1)
                return false;
            // The ordinate itself must be valid. The neighbor comparisons check this too, but a single ordinate or the
            // last ordinate of a forward-only pass has no neighbor to compare with.
            if (_uncertainOrdinates[index].IsValid == false)
                return false;
            // Look backward
            if (lookBackward == true & index > 0)
            {
                if (_uncertainOrdinates[index].OrdinateValid(_uncertainOrdinates[index - 1], StrictX, StrictY, OrderX, OrderY, false, AllowDifferentDistributionTypes, _validationTailProbability) == false)
                    return false;
            }
            // Look forward
            if (index < _uncertainOrdinates.Count - 1)
            {
                if (_uncertainOrdinates[index].OrdinateValid(_uncertainOrdinates[index + 1], StrictX, StrictY, OrderX, OrderY, true, AllowDifferentDistributionTypes, _validationTailProbability) == false)
                    return false;
            }
            // Passed the test
            return true;
        }

        /// <summary>
        /// Get a list of errors in the UncertainOrderedPairedData object.
        /// </summary>
        /// <returns>A list of strings.</returns>
        public List<string> GetErrors()
        {
            var result = new List<string>();
            if (_isValid == true)
                return result;
            for (int i = 0; i < _uncertainOrdinates.Count - 1; i++)
                // Look forward
                result.AddRange(_uncertainOrdinates[i].OrdinateErrors(_uncertainOrdinates[i + 1], StrictX, StrictY, OrderX, OrderY, true, AllowDifferentDistributionTypes, _validationTailProbability));
            result.AddRange(_uncertainOrdinates.Last().OrdinateErrors());
            return result;
        }

        /// <summary>
        /// Tests for numerical equality between two UncertainOrderedPairedData collections.
        /// </summary>
        /// <param name="left">UncertainOrderedPairedData object to the left of the equality operator.</param>
        /// <param name="right">UncertainOrderedPairedData object to the right of the equality operator.</param>
        /// <returns>True if two objects are numerically equal; otherwise, False.</returns>
        public static bool operator ==(UncertainOrderedPairedData left, UncertainOrderedPairedData right)
        {
            // Check for null arguments. Keep in mind null == null
            if (left is null && right is null)
            {
                return true;
            }
            else if (left is null)
            {
                return false;
            }
            else if (right is null)
            {
                return false;
            }
            if ((left._uncertainOrdinates == null) && (right._uncertainOrdinates == null))
            {
                return true;
            }
            else if (left._uncertainOrdinates == null)
            {
                return false;
            }
            else if (right._uncertainOrdinates == null)
            {
                return false;
            }
            if (left.Count != right.Count)
                return false;
            for (int i = 0, loopTo = left.Count - 1; i <= loopTo; i++)
            {
                if (left._uncertainOrdinates[i] != right._uncertainOrdinates[i])
                    return false;
            }
            return true;
        }

        /// <summary>
        /// Tests for numerical inequality between two UncertainOrderedPairedData collections.
        /// </summary>
        /// <param name="left">UncertainOrderedPairedData object to the left of the inequality operator.</param>
        /// <param name="right">UncertainOrderedPairedData object to the right of the inequality operator.</param>
        /// <returns>True if two objects are not numerically equal; otherwise, False.</returns>
        public static bool operator !=(UncertainOrderedPairedData left, UncertainOrderedPairedData right)
        {
            return !(left == right);
        }

        /// <summary>
        /// Determines whether the specified object is equal to the current object.
        /// </summary>
        /// <param name="obj">The object to compare with the current object.</param>
        /// <returns>True if the specified object is equal to the current object; otherwise, False.</returns>
        public override bool Equals(object? obj)
        {
            if (obj is UncertainOrderedPairedData other)
            {
                return this == other;
            }
            return false;
        }

        /// <summary>
        /// Serves as the default hash function.
        /// </summary>
        /// <returns>A hash code for the current object.</returns>
        public override int GetHashCode()
        {
            unchecked
            {
                int hash = 17;
                if (_uncertainOrdinates != null)
                {
                    foreach (var ordinate in _uncertainOrdinates)
                    {
                        hash = hash * 23 + ordinate.GetHashCode();
                    }
                }
                return hash;
            }
        }


        /// <summary>
        /// Get and sets the element at the specific index.
        /// </summary>
        /// <param name="index">The zero-based index of the element to get or set</param>
        public UncertainOrdinate this[int index]
        {
            get { return _uncertainOrdinates[index]; }
            set
            {
                if (_uncertainOrdinates[index] != value)
                {
                    var oldvalue = _uncertainOrdinates[index];
                    _uncertainOrdinates[index] = value;
                    if (_isValid == true)
                    {
                        if (OrdinateValid(index) == false) { _isValid = false; }
                    }
                    else
                    {
                        if (OrdinateValid(index) == true) { Validate(); }
                    }
                    if (SuppressCollectionChanged == false)
                    {
                        CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Replace, value, oldvalue, index));
                    }
                }
            }
        }

        /// <summary>
        /// Determines the index of a specific ordinate in the collection.
        /// </summary>
        /// <param name="item">The ordinate to locate in the collection.</param>
        /// <returns>The index of ordinate item if found in the list; otherwise, -1.</returns>
        public int IndexOf(UncertainOrdinate item)
        {
            return _uncertainOrdinates.IndexOf(item);
        }

        /// <summary>
        /// Removes the first occurrence of a target ordinate from the collection.
        /// </summary>
        /// <param name="item">The ordinate to remove from the collection.</param>
        /// <returns>True if item was successfully removed from the collection; otherwise, False.</returns>
        public bool Remove(UncertainOrdinate item)
        {
            int itemIndex = IndexOf(item);
            if (itemIndex == -1)
                return false;
            _uncertainOrdinates.RemoveAt(itemIndex);
            Validate();
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Remove, item, itemIndex));
            return true;
        }

        /// <summary>
        /// Removes the ordinate from the collection at the specified index.
        /// </summary>
        /// <param name="index">The zero-based index of the item to remove.</param>
        public void RemoveAt(int index)
        {
            var itemRemoved = _uncertainOrdinates[index];
            _uncertainOrdinates.RemoveAt(index);
            Validate();
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Remove, itemRemoved, index));
        }

        /// <summary>
        /// Removes a range of ordinates from the collection.
        /// </summary>
        /// <param name="index">The zero-based starting index of the range of elements to remove.</param>
        /// <param name="count">The number of elements to remove.</param>
        public void RemoveRange(int index, int count)
        {
            var itemsRemoved = new UncertainOrdinate[count];
            int counter = 0;
            for (int i = index; i <= index + count - 1; i++)
            {
                itemsRemoved[counter] = _uncertainOrdinates[i];
                counter += 1;
            }

            _uncertainOrdinates.RemoveRange(index, count);
            Validate();
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Remove, itemsRemoved, index));
        }

        /// <summary>
        /// Removes a range of ordinates from the collection at specified positions.
        /// </summary>
        /// <param name="rowIndicesToRemove">The zero-based indices of the items to remove.</param>
        public void RemoveRange(int[] rowIndicesToRemove)
        {
            if ((rowIndicesToRemove == null) || rowIndicesToRemove.Count() == 0)
                return;
            // Need to remove from last to first. Can't assume that the array is sorted. need to clone array to ensure the original index array is maintained.
            int[] sortedIndices = (int[])rowIndicesToRemove.Clone();
            Array.Sort(sortedIndices);
            var removedItems = new List<UncertainOrdinate>();
            bool isContinuous = true;
            for (int i = sortedIndices.Count() - 1; i >= 0; i -= 1)
            {
                if (i < sortedIndices.Count() - 1 && sortedIndices[i] != sortedIndices[i + 1] - 1)
                    isContinuous = false;
                removedItems.Add(_uncertainOrdinates[sortedIndices[i]]);
                _uncertainOrdinates.RemoveAt(sortedIndices[i]);
            }
            Validate();
            if (SuppressCollectionChanged == false)
            {
                if (isContinuous)
                {
                    CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Remove, removedItems, sortedIndices[0]));
                }
                else
                {
                    CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Remove, removedItems));
                }
            }
        }

        /// <summary>
        /// Adds an ordinate to the collection.
        /// </summary>
        /// <param name="item">The ordinate to add to the collection.</param>
        public void Add(UncertainOrdinate item)
        {
            _uncertainOrdinates.Add(item);
            if (OrdinateValid(_uncertainOrdinates.Count - 1) == false)
                _isValid = false;
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Add, item, _uncertainOrdinates.Count - 1));
        }

        /// <summary>
        /// Appends an ordinate during deserialization without validation or collection notifications.
        /// </summary>
        /// <param name="item">The reconstructed ordinate to append.</param>
        /// <remarks>Call <see cref="Validate"/> after loading all ordinates and clearing <see cref="SuppressCollectionChanged"/>.</remarks>
        internal void AddWithoutValidating(UncertainOrdinate item)
        {
            _uncertainOrdinates.Add(item);
        }

        /// <summary>
        /// Add a series of ordinates to the collection.
        /// </summary>
        /// <param name="items">Items to be added to the collection.</param>
        public void AddRange(IList<UncertainOrdinate> items)
        {
            if ((items == null) || items.Count == 0)
                return;
            int startIndex = _uncertainOrdinates.Count - 1;
            foreach (var ordinate in items)
            {
                _uncertainOrdinates.Add(ordinate);
                if (OrdinateValid(_uncertainOrdinates.Count - 1) == false)
                    _isValid = false;
            }
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Add, items.ToList(), startIndex));
        }

        /// <summary>
        /// Inserts an item to the collection of ordinates.
        /// </summary>
        /// <param name="index">The zero-based index at which item should be inserted.</param>
        /// <param name="item">The ordinate to insert into the collection.</param>
        public void Insert(int index, UncertainOrdinate item)
        {
            _uncertainOrdinates.Insert(index, item);
            // only need to set valid state if it is true..if it is already false then inserting can't make it true.
            if (_isValid == true)
            {
                if (OrdinateValid(index) == false)
                    _isValid = false;
            }

            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Add, item, index));
        }

        /// <summary>
        /// Insert a range of items into the collection of ordinates.
        /// </summary>
        /// <param name="index">The zero-based index at which the items will be inserted.</param>
        /// <param name="items">The ordinates to insert into the collection.</param>
        public void InsertRange(int index, IList<UncertainOrdinate> items)
        {
            if ((items == null) || items.Count == 0)
                return;
            _uncertainOrdinates.InsertRange(index, items);
            for (int i = index; i <= index + items.Count - 1; i++)
            {
                if (_isValid == true)
                {
                    // Each newly inserted position must be validated against its own neighbors,
                    // not the constant first insertion index.
                    if (OrdinateValid(i) == false)
                        _isValid = false;
                }
            }
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Add, items.ToList(), index));
        }

        /// <summary>
        /// Removes all ordinates form the collection and sets count to zero.
        /// </summary>
        public void Clear()
        {
            if (_uncertainOrdinates.Count == 0)
                return;

            bool wasSuppressed = SuppressCollectionChanged;
            SuppressCollectionChanged = true;
            _uncertainOrdinates.Clear();
            SuppressCollectionChanged = wasSuppressed;

            _isValid = true;
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Reset));
        }

        /// <summary>
        /// Determines whether the collection contains a specific uncertain ordinate.
        /// </summary>
        /// <param name="item">The uncertain ordinate to locate in the collection.</param>
        /// <returns>True if ordinate is found in the collection; otherwise, false.</returns>
        public bool Contains(UncertainOrdinate item)
        {
            return _uncertainOrdinates.Contains(item);
        }

        /// <summary>
        /// Copies the ordinates to an System.Array, starting at a particular System.Array index.
        /// </summary>
        /// <param name="array">The one-dimensional System.Array that is the destination of the elements copied
        /// from. The System.Array must have zero-based indexing.</param>
        /// <param name="arrayIndex">The zero-based index in array at which copying begins.</param>
        public void CopyTo(UncertainOrdinate[] array, int arrayIndex)
        {
            _uncertainOrdinates.CopyTo(array, arrayIndex);
        }

        /// <summary>
        /// Returns an enumerator that iterates through the collection.
        /// </summary>
        /// <returns>An enumerator for the collection.</returns>
        public IEnumerator<UncertainOrdinate> GetEnumerator()
        {
            return _uncertainOrdinates.GetEnumerator();
        }

        /// <summary>
        /// Returns an enumerator that iterates through the collection.
        /// </summary>
        /// <returns>An enumerator for the collection.</returns>
        IEnumerator IEnumerable.GetEnumerator()
        {
            return _uncertainOrdinates.GetEnumerator();
        }

        /// <summary>
        /// Writes the ordinates and validation settings as JSON without DTOs or serialization attributes.
        /// </summary>
        /// <returns>The JSON object representing this collection.</returns>
        /// <remarks>
        /// Uses the same format as <see cref="UncertainOrderedPairedDataConverter"/> with default serializer options:
        /// property names are case-sensitive, enums are numeric, and non-finite X values and the default NaN tail
        /// probability are strings. Distributions use <see cref="UnivariateDistributionConverter"/> explicitly.
        /// Computed validity and collection notification state are omitted.
        /// </remarks>
        public string ToJson()
        {
            using var stream = new MemoryStream();
            using (var writer = new Utf8JsonWriter(stream))
            {
                writer.WriteStartObject();
                writer.WriteBoolean(nameof(StrictX), StrictX);
                writer.WriteBoolean(nameof(StrictY), StrictY);
                writer.WriteNumber(nameof(OrderX), (int)OrderX);
                writer.WriteNumber(nameof(OrderY), (int)OrderY);
                writer.WriteNumber(nameof(Distribution), (int)Distribution);
                writer.WriteBoolean(nameof(AllowDifferentDistributionTypes), AllowDifferentDistributionTypes);
                writer.WritePropertyName(nameof(ValidationTailProbability));
                WriteJsonDouble(writer, ValidationTailProbability);
                writer.WriteStartArray("Ordinates");
                for (int i = 0; i < Count; i++)
                {
                    var ordinate = _uncertainOrdinates[i];
                    writer.WriteStartObject();
                    writer.WritePropertyName(nameof(UncertainOrdinate.X));
                    WriteJsonDouble(writer, ordinate.X);
                    writer.WritePropertyName(nameof(UncertainOrdinate.Y));
                    if (ordinate.Y is null)
                        writer.WriteNullValue();
                    else
                        _jsonDistributionConverter.Write(writer, ordinate.Y, JsonSerializerOptions.Default);
                    writer.WriteEndObject();
                }
                writer.WriteEndArray();
                writer.WriteEndObject();
            }
            return Encoding.UTF8.GetString(stream.GetBuffer(), 0, checked((int)stream.Length));
        }

        /// <summary>
        /// Reads JSON directly into a collection and recomputes validity after loading.
        /// </summary>
        /// <param name="json">The JSON object to read, or the JSON literal null.</param>
        /// <returns>The reconstructed collection, or null for the JSON literal null.</returns>
        /// <exception cref="ArgumentNullException"><paramref name="json"/> is null.</exception>
        /// <exception cref="JsonException">The JSON is malformed, required properties are missing, a Y distribution is null, or the tail probability is invalid.</exception>
        /// <remarks>
        /// Reads the default format written by <see cref="ToJson"/> or <see cref="UncertainOrderedPairedDataConverter"/>.
        /// Properties may appear in any order. Unknown properties are skipped; repeated properties use the last value.
        /// Ordinates are appended directly to the collection without an intermediate DTO collection or per-add validation.
        /// Distribution reconstruction uses <see cref="UnivariateDistributionConverter"/> explicitly.
        /// </remarks>
        public static UncertainOrderedPairedData? FromJson(string json)
        {
            if (json is null) throw new ArgumentNullException(nameof(json));
            var reader = new Utf8JsonReader(Encoding.UTF8.GetBytes(json));
            if (!reader.Read()) throw new JsonException("Expected a collection object.");
            if (reader.TokenType == JsonTokenType.Null)
            {
                if (reader.Read()) throw new JsonException("Unexpected content after the collection.");
                return null;
            }
            if (reader.TokenType != JsonTokenType.StartObject) throw new JsonException("Expected a collection object.");

            var result = new UncertainOrderedPairedData(false, SortOrder.None, false, SortOrder.None, UnivariateDistributionType.Deterministic);
            int propertiesRead = 0;
            while (reader.Read() && reader.TokenType != JsonTokenType.EndObject)
            {
                if (reader.TokenType != JsonTokenType.PropertyName) throw new JsonException("Expected a collection property.");
                // Each required property has one bit so missing properties cannot silently use defaults.
                int property = reader.ValueTextEquals(nameof(StrictX)) ? 1
                    : reader.ValueTextEquals(nameof(StrictY)) ? 2
                    : reader.ValueTextEquals(nameof(OrderX)) ? 4
                    : reader.ValueTextEquals(nameof(OrderY)) ? 8
                    : reader.ValueTextEquals(nameof(Distribution)) ? 16
                    : reader.ValueTextEquals(nameof(AllowDifferentDistributionTypes)) ? 32
                    : reader.ValueTextEquals(nameof(ValidationTailProbability)) ? 64
                    : reader.ValueTextEquals("Ordinates") ? 128 : 0;
                if (!reader.Read()) throw new JsonException("Expected a collection property value.");
                switch (property)
                {
                    case 1: result._strictX = ReadJsonBoolean(ref reader); break;
                    case 2: result._strictY = ReadJsonBoolean(ref reader); break;
                    case 4: result._orderX = (SortOrder)ReadJsonInt32(ref reader); break;
                    case 8: result._orderY = (SortOrder)ReadJsonInt32(ref reader); break;
                    case 16: result.Distribution = (UnivariateDistributionType)ReadJsonInt32(ref reader); break;
                    case 32: result._allowDifferentDistributionTypes = ReadJsonBoolean(ref reader); break;
                    case 64: result._validationTailProbability = ReadJsonDouble(ref reader); break;
                    case 128: ReadJsonOrdinates(ref reader, result._uncertainOrdinates); break;
                    default: reader.Skip(); break;
                }
                propertiesRead |= property;
            }
            if (reader.TokenType != JsonTokenType.EndObject || propertiesRead != 255)
                throw new JsonException("All collection settings and Ordinates are required.");
            if (reader.Read()) throw new JsonException("Unexpected content after the collection.");
            try
            {
                UncertainOrdinate.ValidateTailProbability(result._validationTailProbability);
            }
            catch (ArgumentOutOfRangeException exception)
            {
                throw new JsonException("Invalid validation tail probability.", exception);
            }
            result.Validate();
            return result;
        }

        /// <summary>
        /// Reads an ordinate array directly into collection storage.
        /// </summary>
        /// <param name="reader">The reader positioned at the array.</param>
        /// <param name="ordinates">The destination list, whose contents are replaced.</param>
        /// <exception cref="JsonException">The array or an ordinate is invalid.</exception>
        private static void ReadJsonOrdinates(ref Utf8JsonReader reader, List<UncertainOrdinate> ordinates)
        {
            if (reader.TokenType != JsonTokenType.StartArray) throw new JsonException("Ordinates must be an array.");
            ordinates.Clear();
            while (reader.Read())
            {
                if (reader.TokenType == JsonTokenType.EndArray) return;
                ordinates.Add(ReadJsonOrdinate(ref reader));
            }
            throw new JsonException("Incomplete ordinate array.");
        }

        /// <summary>
        /// Reads an ordinate and computes its validity through the existing constructor.
        /// </summary>
        /// <param name="reader">The reader positioned at the ordinate object.</param>
        /// <returns>The reconstructed ordinate.</returns>
        /// <exception cref="JsonException">The object is invalid, X or Y is missing, or Y cannot be reconstructed.</exception>
        private static UncertainOrdinate ReadJsonOrdinate(ref Utf8JsonReader reader)
        {
            if (reader.TokenType != JsonTokenType.StartObject) throw new JsonException("Expected an ordinate object.");
            double x = 0;
            UnivariateDistributionBase? y = null;
            bool hasX = false;
            bool hasY = false;
            while (reader.Read() && reader.TokenType != JsonTokenType.EndObject)
            {
                if (reader.TokenType != JsonTokenType.PropertyName) throw new JsonException("Expected an ordinate property.");
                bool isX = reader.ValueTextEquals(nameof(UncertainOrdinate.X));
                bool isY = reader.ValueTextEquals(nameof(UncertainOrdinate.Y));
                if (!reader.Read()) throw new JsonException("Expected an ordinate property value.");
                if (isX)
                {
                    x = ReadJsonDouble(ref reader);
                    hasX = true;
                }
                else if (isY)
                {
                    y = _jsonDistributionConverter.Read(ref reader, typeof(UnivariateDistributionBase), JsonSerializerOptions.Default);
                    hasY = true;
                }
                else
                {
                    reader.Skip();
                }
            }
            if (reader.TokenType != JsonTokenType.EndObject || !hasX || !hasY)
                throw new JsonException("Each ordinate requires X and Y.");
            if (y is null) throw new JsonException("Ordinate Y distribution cannot be null.");
            return new UncertainOrdinate(x, y);
        }

        /// <summary>
        /// Reads a JSON boolean without accepting strings or numbers.
        /// </summary>
        /// <param name="reader">The reader positioned at the value.</param>
        /// <returns>The boolean value.</returns>
        /// <exception cref="JsonException">The token is not a boolean.</exception>
        private static bool ReadJsonBoolean(ref Utf8JsonReader reader)
        {
            if (reader.TokenType != JsonTokenType.True && reader.TokenType != JsonTokenType.False)
                throw new JsonException("Expected a boolean.");
            return reader.GetBoolean();
        }

        /// <summary>
        /// Reads a numeric enum value without accepting strings or fractional numbers.
        /// </summary>
        /// <param name="reader">The reader positioned at the value.</param>
        /// <returns>The integer value.</returns>
        /// <exception cref="JsonException">The token is not a 32-bit integer.</exception>
        private static int ReadJsonInt32(ref Utf8JsonReader reader)
        {
            if (reader.TokenType != JsonTokenType.Number || !reader.TryGetInt32(out int value))
                throw new JsonException("Expected a 32-bit integer.");
            return value;
        }

        /// <summary>
        /// Reads a number or a named non-finite floating-point string.
        /// </summary>
        /// <param name="reader">The reader positioned at the value.</param>
        /// <returns>The double value.</returns>
        /// <exception cref="JsonException">The token is not a supported floating-point value.</exception>
        private static double ReadJsonDouble(ref Utf8JsonReader reader)
        {
            if (reader.TokenType == JsonTokenType.Number && reader.TryGetDouble(out double value)) return value;
            if (reader.TokenType == JsonTokenType.String)
            {
                if (reader.ValueTextEquals("NaN")) return double.NaN;
                if (reader.ValueTextEquals("Infinity")) return double.PositiveInfinity;
                if (reader.ValueTextEquals("-Infinity")) return double.NegativeInfinity;
            }
            throw new JsonException("Expected a number or named floating-point value.");
        }

        /// <summary>
        /// Writes finite values as numbers and non-finite values as named strings.
        /// </summary>
        /// <param name="writer">The JSON writer.</param>
        /// <param name="value">The value to write.</param>
        private static void WriteJsonDouble(Utf8JsonWriter writer, double value)
        {
            if (double.IsNaN(value)) writer.WriteStringValue("NaN");
            else if (double.IsPositiveInfinity(value)) writer.WriteStringValue("Infinity");
            else if (double.IsNegativeInfinity(value)) writer.WriteStringValue("-Infinity");
            else writer.WriteNumberValue(value);
        }

        /// <summary>
        /// Converts the uncertain ordered paired data set to an XElement for saving to xml.
        /// </summary>
        /// <returns>An XElement representation of the data.</returns>
        public XElement SaveToXElement()
        {
            var result = new XElement("UncertainOrderedPairedData");
            // Order
            result.SetAttributeValue("X_Strict", StrictX.ToString());
            result.SetAttributeValue("Y_Strict", StrictY.ToString());
            // Get Strictness
            result.SetAttributeValue("X_Order", OrderX.ToString());
            result.SetAttributeValue("Y_Order", OrderY.ToString());
            // Distribution type
            result.SetAttributeValue("Distribution", Distribution.ToString());
            result.SetAttributeValue(nameof(AllowDifferentDistributionTypes), AllowDifferentDistributionTypes.ToString());
            if (!double.IsNaN(_validationTailProbability))
                result.SetAttributeValue(nameof(ValidationTailProbability), _validationTailProbability.ToString("G17", CultureInfo.InvariantCulture));
            // 
            var curveElement = new XElement("Ordinates");
            for (int i = 0; i < Count; i++) { curveElement.Add(this[i].ToXElement()); }
            // 
            result.Add(curveElement);
            return result;
        }

        #endregion
    }
}   