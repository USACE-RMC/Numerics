using System;
using System.Collections;
using System.Collections.Generic;
using System.Collections.Specialized;
using System.Data;
using System.Linq;
using System.Xml.Linq;
using Numerics.Distributions;

namespace Numerics.Data
{

    /// <summary>
    /// Class designed to store x-y data that is ordered for both the x and y values.
    /// </summary>
    /// <remarks>
    ///     <b> Authors:</b>
    ///     Woodrow Fields, USACE Risk Management Center, woodrow.l.fields@usace.army.mil
    /// <para>
    /// <b> Description: </b>
    /// The most common use case for this class is to store curve data such as a cumulative distribution function.
    /// One of the more powerful functions associated with this class is the Transform() function which allows to transform
    /// the OrderedPairedData class with another to create a new class. Common use cases of the Transform() function include
    /// transforming a flood frequency function into a stage frequency function using a flow-stage rating curve.
    /// </para>
    /// </remarks> 
    [Serializable]
    public class OrderedPairedData : IList<Ordinate>, INotifyCollectionChanged
    {
        #region Search Properties

        /// <summary>
        /// Keeps track of the starting search location for x-values. 
        /// </summary>
        public int XSearchStart { get; set; }

        /// <summary>
        /// Keeps track of the starting search location for y-values. 
        /// </summary>
        public int YSearchStart { get; set; }

        /// <summary>
        /// Determines whether to use a smart searching algorithm or just sequential search.
        /// </summary>
        public bool UseSmartSearch { get; set; } = true;

        /// <summary>
        /// The maximum distance between consecutive x-search results for which those searches are still
        /// treated as correlated, selecting the hunt search over bisection.
        /// </summary>
        /// <remarks>
        /// Computed from the collection size as the Numerical Recipes N^0.25 hunt
        /// heuristic, matching the Interpolater's window: the window scales as Count^0.25 with a
        /// floor of 1, so consecutive nearby lookups take the hunt path in
        /// <see cref="SearchX(double)"/>. The value affects only which search path runs (hunt and bisection return the same
        /// bracket for the same input), so it is a performance characteristic rather than a
        /// correctness one. <see cref="XSearchStart"/> and <see cref="UseSmartSearch"/> are public and
        /// settable, so a consumer can steer the search directly.
        /// </remarks>
        private int XdeltaStart => SearchWindow;

        /// <summary>
        /// The maximum distance between consecutive y-search results for which those searches are still
        /// treated as correlated, selecting the hunt search over bisection.
        /// </summary>
        /// <remarks>
        /// Computed from the collection size, exactly like <see cref="XdeltaStart"/>:
        /// the window scales as Count^0.25 with a floor of 1, so consecutive nearby lookups take
        /// the hunt path. The effect is confined to which search path runs, never to the bracket
        /// returned.
        /// </remarks>
        private int YdeltaStart => SearchWindow;

        /// <summary>
        /// The correlated-search window, Max(1, (int)Count^0.25), for the current collection size.
        /// </summary>
        /// <remarks>
        /// The power is evaluated once per collection size: the window is held with the size it was computed for
        /// and computed again when the size differs. The fields are not serialized and start at zero, which no
        /// computed window equals, so a new or deserialized collection computes the window on its first search.
        /// </remarks>
        internal int SearchWindow
        {
            get
            {
                int count = Count;
                if (_searchWindow == 0 || _searchWindowCount != count)
                {
                    _searchWindow = Math.Max(1, (int)Math.Pow(count, 0.25));
                    _searchWindowCount = count;
                }
                return _searchWindow;
            }
        }

        /// <summary>
        /// The search window computed for <see cref="_searchWindowCount"/> ordinates, or zero when none has been computed.
        /// </summary>
        [NonSerialized]
        private int _searchWindow;

        /// <summary>
        /// The collection size for which <see cref="_searchWindow"/> was computed.
        /// </summary>
        [NonSerialized]
        private int _searchWindowCount;

        /// <summary>
        /// Determines which search method to use. If values are correlated, use the Hunt method. 
        /// </summary>
        private bool Xcorrelated = false;

        /// <summary>
        /// Determines which search method to use. If values are correlated, use the Hunt method. 
        /// </summary>
        private bool Ycorrelated = false;

        #endregion

        #region Members

        private bool _strictX;
        private bool _strictY;
        private SortOrder _orderX;
        private SortOrder _orderY;
        private List<Ordinate> _ordinates;

        /// <inheritdoc/>
        public event NotifyCollectionChangedEventHandler? CollectionChanged;

        /// <summary>
        /// Gets or sets a value indicating whether collection changed events are suppressed.
        /// </summary>
        /// <remarks>
        /// <para>
        /// Set this to <c>true</c> before performing a batch of mutations and then
        /// call <see cref="RaiseCollectionChangedReset"/> when the batch is complete.
        /// This avoids firing an event for every individual mutation.
        /// </para>
        /// </remarks>
        public bool SuppressCollectionChanged { get; set; } = false;

        /// <summary>
        /// Represents if the paired dataset has valid ordinates and order.
        /// </summary>
        /// <returns>boolean representing data validity.</returns>
        /// <remarks>
        /// Every ordinate must be finite and each pair of neighbors must satisfy the strictness and sort order settings.
        /// A non-finite last ordinate, or a single non-finite ordinate, also makes the data invalid.
        /// </remarks>
        public bool IsValid { get; private set; }

        /// <summary>
        /// Number of ordinates in the dataset.
        /// </summary>
        /// <returns>Integer representing the number of ordinates.</returns>
        public int Count => _ordinates.Count;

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
        /// ReadOnly is an implementation of ICollection and not implemented for this class.
        /// </summary>
        /// <returns>Boolean.</returns>
        bool ICollection<Ordinate>.IsReadOnly => false;

        #endregion

        #region Construction

        /// <summary>
        /// Create empty instance of the ordered paired data class.
        /// </summary>
        /// <param name="strictOnX">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="xOrder">Order of the x values.</param>
        /// <param name="strictOnY">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="yOrder">Order of the y values.</param>
        /// <param name="capacity"> Optional, capacity of the collection.</param>
        public OrderedPairedData(bool strictOnX, SortOrder xOrder, bool strictOnY, SortOrder yOrder, int capacity = 0)
        {
            if (capacity > 0)
            {
                _ordinates = new List<Ordinate>(capacity);
            }
            else
            {
                _ordinates = new List<Ordinate>();
            }
            //
            StrictX = strictOnX;
            StrictY = strictOnY;
            OrderX = xOrder;
            OrderY = yOrder;
            Validate();
        }

        /// <summary>
        /// Create an instance of the ordered paired data class with defined ordinate data.
        /// </summary>
        /// <param name="xData">Ordinate x values.</param>
        /// <param name="yData">Ordinate y values.</param>
        /// <param name="strictOnX">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="xOrder">Order of the x values.</param>
        /// <param name="strictOnY">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="yOrder">Order of the y values.</param>
        public OrderedPairedData(IList<double> xData, IList<double> yData, bool strictOnX, SortOrder xOrder, bool strictOnY, SortOrder yOrder)
        {
            StrictX = strictOnX;
            StrictY = strictOnY;
            OrderX = xOrder;
            OrderY = yOrder;
            _ordinates = new List<Ordinate>(xData.Count);
            for (int i = 0; i < xData.Count; i++) { _ordinates.Add(new Ordinate(xData[i], yData[i])); }
            Validate();
        }

        /// <summary>
        /// Create an instance of the ordered paired data class with defined ordinate data.
        /// </summary>
        /// <param name="data">Ordinate values.</param>
        /// <param name="strictOnX">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="xOrder">Order of the x values.</param>
        /// <param name="strictOnY">Boolean indicating if x values are strictly increasing/decreasing. True means x values cannot be equal.</param>
        /// <param name="yOrder">Order of the y values.</param>
        public OrderedPairedData(IList<Ordinate> data, bool strictOnX, SortOrder xOrder, bool strictOnY, SortOrder yOrder)
        {
            StrictX = strictOnX;
            StrictY = strictOnY;
            OrderX = xOrder;
            OrderY = yOrder;
            _ordinates = new List<Ordinate>(data.Count);
            for (int i = 0; i < data.Count; i++) { _ordinates.Add(new Ordinate(data[i].X, data[i].Y)); }
            Validate();
        }

        /// <summary>
        /// Create a new instance of the ordered paired data class from an XElement XML object.
        /// </summary>
        /// <param name="el"> The XElement the OrderedPairedData object is being created from </param>
        public OrderedPairedData(XElement el)
        {
            // Get Strictness
            bool strict = false;
            var strictXAttr = el.Attribute(nameof(StrictX));
            if (strictXAttr != null) { bool.TryParse(strictXAttr.Value, out strict); }
            StrictX = strict;

            strict = false;
            var strictYAttr = el.Attribute(nameof(StrictY));
            if (strictYAttr != null) { bool.TryParse(strictYAttr.Value, out strict); }
            StrictY = strict;

            // Get Order
            SortOrder order = SortOrder.None;
            var orderXAttr = el.Attribute(nameof(OrderX));
            if (orderXAttr != null) { Enum.TryParse(orderXAttr.Value, out order); }
            OrderX = order;

            order = SortOrder.None;
            var orderYAttr = el.Attribute(nameof(OrderY));
            if (orderYAttr != null) { Enum.TryParse(orderYAttr.Value, out order); }
            OrderY = order;

            // Ordinates
            var curveEl = el.Element("Ordinates");
            _ordinates = new List<Ordinate>();
            if (curveEl != null)
            {
                foreach (XElement o in curveEl.Elements(nameof(Ordinate)))
                {
                    _ordinates.Add(new Ordinate(o));
                }
            }

            Validate();
        }

        #endregion

        #region Methods

        /// <summary>
        /// Raises a <see cref="NotifyCollectionChangedAction.Reset"/> event
        /// unconditionally, regardless of the <see cref="SuppressCollectionChanged"/> flag.
        /// </summary>
        /// <remarks>
        /// <para>
        /// Call this after a bulk operation once <see cref="SuppressCollectionChanged"/>
        /// has been set back to <c>false</c> (or while still <c>true</c> if desired)
        /// to notify listeners that the collection has changed.
        /// </para>
        /// </remarks>
        public void RaiseCollectionChangedReset()
        {
            CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Reset));
        }

        /// <summary>
        /// Get or set the ordinate at a specified index.
        /// </summary>
        /// <param name="index">Index of ordinate in the collection to manipulate.</param>
        /// <returns>Ordinate at the specified index.</returns>
        public Ordinate this[int index]
        {
            get { return _ordinates[index]; }
            set
            {
                // Compare the bits: Ordinate equality treats NaN as equal to any value, which would skip replacing a NaN.
                if (!SameBits(_ordinates[index], value))
                {
                    var oldValue = _ordinates[index];
                    _ordinates[index] = value;
                    if (IsValid == true)
                    {
                        if (OrdinateValid(index) == false) { IsValid = false; }
                    }
                    else
                    {
                        if (OrdinateValid(index) == true) { Validate(); }
                    }
                    if (SuppressCollectionChanged == false)
                    {
                        CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Replace, value, oldValue, index));
                    }
                }
            }
        }

        /// <summary>
        /// Determines whether two ordinates hold the same X and Y bits.
        /// </summary>
        /// <param name="a">The first ordinate.</param>
        /// <param name="b">The second ordinate.</param>
        private static bool SameBits(Ordinate a, Ordinate b)
        {
            return BitConverter.DoubleToInt64Bits(a.X) == BitConverter.DoubleToInt64Bits(b.X) &&
                   BitConverter.DoubleToInt64Bits(a.Y) == BitConverter.DoubleToInt64Bits(b.Y);
        }

        /// <summary>
        /// Determines the index of a specific ordinate in the collection.
        /// </summary>
        /// <param name="item">The ordinate to locate in the collection.</param>
        /// <returns>The index of ordinate item if found in the list; otherwise, -1.</returns>
        public int IndexOf(Ordinate item)
        {
            return _ordinates.IndexOf(item);
        }

        /// <summary>
        /// Determines the first index of an ordinate where the x and y values are equal in the collection.
        /// </summary>
        /// <param name="xValue">The X value to locate in the collection.</param>
        /// <param name="yValue">The Y value to locate in the collection.</param>
        /// <returns>The index of the first ordinate item with equivalent x and y values if found in the list; otherwise, -1.</returns>
        public int IndexOf(double xValue, double yValue)
        {
            // This function could be really good for getting the index based on the values of the ordinates. It could burn if there are multiple items with the same values and someone is trying to remove a specific ordinate.
            for (int i = 0; i < _ordinates.Count; i++)
            {
                if (Math.Abs(_ordinates[i].X - xValue) <= 0.000000001d && Math.Abs(_ordinates[i].Y - yValue) <= 0.000000001d) return i;
            }
            return -1;
        }

        /// <summary>
        /// Method to determine validity of all ordinates in the collection.
        /// </summary>
        private void Validate()
        {
            if (_ordinates == null) return;
            IsValid = true;
            for (int i = 0; i < _ordinates.Count; i++)
            {
                if (OrdinateValid(i, false) == false)
                {
                    IsValid = false;
                    return;
                }
            }
        }

        /// <summary>
        /// Determines the validity of a specific ordinate at a specified index.
        /// </summary>
        /// <param name="index">The index of ordinate item.</param>
        /// <param name="lookBackward">Optional parameter to also look backward when determining validity of the ordinate. This parameter is included as an optimization for situations where looking at the previous ordinate is not required.</param>
        /// <returns>A boolean that indicates if the ordinate at the specified index is valid or not within the dataset.</returns>
        private bool OrdinateValid(int index, bool lookBackward = true)
        {
            if (index < 0 || index > _ordinates.Count - 1)
                return true;
            // The ordinate itself must be valid. The neighbor comparisons check this too, but the last ordinate
            // of a forward-only pass has no neighbor to compare with.
            if (_ordinates[index].IsValid == false)
                return false;
            // Look backward
            if (lookBackward == true & index > 0)
            {
                if (_ordinates[index].OrdinateValid(_ordinates[index - 1], StrictX, StrictY, OrderX, OrderY, false) == false)
                    return false;
            }
            // Look forward
            if (index < _ordinates.Count - 1)
            {
                if (_ordinates[index].OrdinateValid(_ordinates[index + 1], StrictX, StrictY, OrderX, OrderY, true) == false)
                    return false;
            }
            // Passed the test
            return true;
        }

        /// <summary>
        /// Get a list of errors in the OrderedPairedData object.
        /// </summary>
        /// <returns>A list of strings.</returns>
        public List<string> GetErrors()
        {
            var result = new List<string>();
            if (IsValid) return result;
            for (int i = 0; i < _ordinates.Count - 1; i++)
                // Look forward
                result.AddRange(_ordinates[i].OrdinateErrors(_ordinates[i + 1], StrictX, StrictY, OrderX, OrderY, true));
            result.AddRange(_ordinates.Last().OrdinateErrors());
            return result;
        }

        /// <summary>
        /// Removes the first occurrence of a target ordinate from the collection.
        /// </summary>
        /// <param name="item">The ordinate to remove from the collection.</param>
        /// <returns>True if item was successfully removed from the collection; otherwise, False.</returns>
        public bool Remove(Ordinate item)
        {
            int itemIndex = IndexOf(item);
            if (itemIndex == -1) return false;
            _ordinates.RemoveAt(itemIndex);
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
            if (index < 0 || index >= _ordinates.Count) { return; }
            var item = _ordinates[index];
            _ordinates.RemoveAt(index);
            Validate();
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Remove, item, index));
        }

        /// <summary>
        /// Removes a range of ordinates from the collection.
        /// </summary>
        /// <param name="index">The zero-based starting index of the range of elements to remove.</param>
        /// <param name="count">The number of elements to remove.</param>
        public void RemoveRange(int index, int count)
        {
            // A range reaching the final element (index + count == Count) is a valid removal, so the
            // guard must reject only ranges that run past the end, matching List<T>.RemoveRange.
            if (index < 0 || (index + count) > _ordinates.Count) { return; }
            List<Ordinate> items = new List<Ordinate>();
            for (int i = index; i < index + count; i++) { items.Add(_ordinates[i]); }
            _ordinates.RemoveRange(index, count);
            Validate();
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Remove, items, index));
        }

        /// <summary>
        /// Adds an ordinate to the collection.
        /// </summary>
        /// <param name="item">The ordinate to add to the collection.</param>
        public void Add(Ordinate item)
        {
            _ordinates.Add(item);
            // only need to set valid state if it is true. if it is already false then appending can't make it true.
            if (IsValid) IsValid = OrdinateValid(_ordinates.Count - 1);
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Add, item, _ordinates.Count - 1));
        }

        /// <summary>
        /// Inserts an item to the collection of ordinates.
        /// </summary>
        /// <param name="index">The zero-based index at which item should be inserted.</param>
        /// <param name="item">The ordinate to insert into the collection.</param>
        public void Insert(int index, Ordinate item)
        {
            _ordinates.Insert(index, item);
            // only need to set valid state if it is true. if it is already false then inserting can't make it true.
            if (IsValid) IsValid = OrdinateValid(index);
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Add, item, index));
        }

        /// <summary>
        /// Removes all ordinates form the collection and sets count to zero.
        /// </summary>
        public void Clear()
        {
            if (_ordinates.Count == 0)
                return;

            bool wasSuppressed = SuppressCollectionChanged;
            SuppressCollectionChanged = true;
            _ordinates.Clear();
            SuppressCollectionChanged = wasSuppressed;

            IsValid = true;
            if (SuppressCollectionChanged == false)
                CollectionChanged?.Invoke(this, new NotifyCollectionChangedEventArgs(NotifyCollectionChangedAction.Reset));
        }

        /// <summary>
        /// Determines whether the collection contains a specific ordinate.
        /// </summary>
        /// <param name="item">The ordinate to locate in the collection.</param>
        /// <returns>True if ordinate is found in the collection; otherwise, false.</returns>
        public bool Contains(Ordinate item)
        {
            return IndexOf(item) != -1;
        }

        /// <summary>
        /// Copies the ordinates to an System.Array, starting at a particular System.Array index.
        /// </summary>
        /// <param name="array">The one-dimensional System.Array that is the destination of the elements copied
        /// from. The System.Array must have zero-based indexing.</param>
        /// <param name="arrayIndex">The zero-based index in array at which copying begins.</param>
        public void CopyTo(Ordinate[] array, int arrayIndex)
        {
            _ordinates.CopyTo(array, arrayIndex);
        }

        /// <summary>
        /// Clones the object to a new object.
        /// </summary>
        /// <returns>Clone of target OrderedPairedData collection.</returns>
        public OrderedPairedData Clone()
        {
            return new OrderedPairedData(_ordinates, StrictX, OrderX, StrictY, OrderY);
        }

        /// <summary>
        /// Clones the object to a new object without validating the ordinates again.
        /// </summary>
        /// <returns>A copy with the same ordinates, order settings and <see cref="IsValid"/> state as this collection.</returns>
        /// <remarks>
        /// <para>
        /// Intended for fan-out of an already validated curve, for example one copy per Monte Carlo worker. The ordinates
        /// are copied as they are, in one array copy, and <see cref="IsValid"/> is taken from this collection instead of
        /// being recomputed. As with <see cref="Clone"/>, event handlers are not copied and the search state starts fresh.
        /// </para>
        /// <para>
        /// For ordinates built with the <see cref="Ordinate(double, double)"/> constructor the copy equals <see cref="Clone"/>.
        /// <see cref="Clone"/> rebuilds each ordinate, which recomputes <see cref="Ordinate.IsValid"/>, and validates the
        /// whole collection, so it can differ when an ordinate's fields were set directly.
        /// </para>
        /// </remarks>
        public OrderedPairedData CloneWithoutValidation()
        {
            return new OrderedPairedData(this);
        }

        /// <summary>
        /// Creates a copy of the ordinates and settings of another collection without validation.
        /// </summary>
        /// <param name="source">The collection to copy.</param>
        private OrderedPairedData(OrderedPairedData source)
        {
            _strictX = source._strictX;
            _strictY = source._strictY;
            _orderX = source._orderX;
            _orderY = source._orderY;
            _ordinates = new List<Ordinate>(source._ordinates);
            IsValid = source.IsValid;
        }

        /// <summary>
        /// Create an inverted function.
        /// </summary>
        public OrderedPairedData Invert()
        {
            var invertedOrdinates = new Ordinate[_ordinates.Count];
            for (int i = 0; i < _ordinates.Count; i++)
                invertedOrdinates[i] = new Ordinate(_ordinates[i].Y, _ordinates[i].X);
            return new OrderedPairedData(invertedOrdinates, StrictY, OrderY, StrictX, OrderX);
        }

        /// <summary>
        /// Returns an enumerator that iterates through the collection.
        /// </summary>
        /// <returns>An enumerator for the collection.</returns>
        public IEnumerator<Ordinate> GetEnumerator()
        {
            return _ordinates.GetEnumerator();
        }

        /// <summary>
        /// Returns an enumerator that iterates through the collection.
        /// </summary>
        /// <returns>An enumerator for the collection.</returns>
        IEnumerator IEnumerable.GetEnumerator()
        {
            return _ordinates.GetEnumerator();
        }

        /// <summary>
        /// Tests for numerical equality between two OrderedPairedData collection.
        /// </summary>
        /// <param name="left">OrderedPairedData object to the left of the equality operator.</param>
        /// <param name="right">OrderedPairedData object to the right of the equality operator.</param>
        /// <returns>True if two objects are numerically equal; otherwise, False.</returns>
        public static bool operator ==(OrderedPairedData left, OrderedPairedData right)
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
            if ((left._ordinates == null) && (right._ordinates == null))
            {
                return true;
            }
            else if (left._ordinates == null)
            {
                return false;
            }
            else if (right._ordinates == null)
            {
                return false;
            }
            if (left.Count != right.Count) return false;
            for (int i = 0; i < left._ordinates.Count; i++)
            {
                if (Math.Abs(left._ordinates[i].X - right._ordinates[i].X) > 0.0000000000001d)
                    return false;
                if (Math.Abs(left._ordinates[i].Y - right._ordinates[i].Y) > 0.0000000000001d)
                    return false;
            }
            return true;
        }

        /// <summary>
        /// Tests for numerical inequality between two OrderedPairedData collection.
        /// </summary>
        /// <param name="left">OrderedPairedData object to the left of the inequality operator.</param>
        /// <param name="right">OrderedPairedData object to the right of the inequality operator.</param>
        /// <returns>True if two objects are not numerically equal; otherwise, False.</returns>
        public static bool operator !=(OrderedPairedData left, OrderedPairedData right)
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
            if (obj is OrderedPairedData other)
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
                if (_ordinates != null)
                {
                    foreach (var ordinate in _ordinates)
                    {
                        hash = hash * 23 + ordinate.X.GetHashCode();
                        hash = hash * 23 + ordinate.Y.GetHashCode();
                    }
                }
                return hash;
            }
        }

        /// <summary>
        /// Calculates the area between the Y values and the zero axis using the trapezoidal approximation.
        /// </summary>
        /// <returns>The area under the curve.</returns>
        public double TrapezoidalAreaUnderY()
        {
            double sum = 0d;
            if (OrderX == SortOrder.Ascending)
            {
                for (int i = 1; i < _ordinates.Count; i++)
                    sum += 0.5d * (_ordinates[i].X - _ordinates[i - 1].X) * (_ordinates[i - 1].Y + _ordinates[i].Y);
            }
            else if (OrderX == SortOrder.Descending)
            {
                for (int i = 1; i < _ordinates.Count; i++)
                    sum += 0.5d * (_ordinates[i - 1].X - _ordinates[i].X) * (_ordinates[i - 1].Y + _ordinates[i].Y);
            }
            else
            {
                throw new InvalidConstraintException("Unable to calculate area under y with no guarantee of sort order on x.");
            }
            return sum;
        }

        /// <summary>
        /// Calculates the area between the X values and the zero axis using the trapezoidal approximation.
        /// </summary>
        /// <returns>The area under the curve.</returns>
        public double TrapezoidalAreaUnderX()
        {
            double sum = 0d;
            if (OrderY == SortOrder.Ascending)
            {
                for (int i = 1; i < _ordinates.Count; i++)
                    sum += 0.5d * (_ordinates[i].Y - _ordinates[i - 1].Y) * (_ordinates[i - 1].X + _ordinates[i].X);
            }
            else if (OrderY == SortOrder.Descending)
            {
                for (int i = 1; i < _ordinates.Count; i++)
                    sum += 0.5d * (_ordinates[i - 1].Y - _ordinates[i].Y) * (_ordinates[i - 1].X + _ordinates[i].X);
            }
            else
            {
                throw new InvalidConstraintException("Unable to calculate area under x with no guarantee of sort order on y.");
            }
            return sum;
        }

        /// <summary>
        /// Converts the ordered paired data set to an XElement for saving to XML.
        /// </summary>
        /// <returns>An XElement representation of the data.</returns>
        public XElement SaveToXElement()
        {
            var result = new XElement(nameof(OrderedPairedData));
            // 
            // Order
            result.SetAttributeValue(nameof(StrictX), StrictX.ToString());
            result.SetAttributeValue(nameof(StrictY), StrictY.ToString());
            // Get Strictness
            result.SetAttributeValue(nameof(OrderX), OrderX.ToString());
            result.SetAttributeValue(nameof(OrderY), OrderY.ToString());
            // 
            var curveElement = new XElement("Ordinates");
            for (int i = 0; i < Count; i++) { curveElement.Add(this[i].ToXElement()); }
            // 
            result.Add(curveElement);
            return result;
        }

        #endregion

        #region Interpolation

        /// <summary>
        /// Returns the limit of the linear interpolation b1 + (a − a1)/(a2 − a1)·(b2 − b1), in transform space, where an
        /// infinite segment end makes the formula NaN.
        /// </summary>
        /// <param name="a">The lookup coordinate.</param>
        /// <param name="a1">The lookup coordinate at the segment start.</param>
        /// <param name="a2">The lookup coordinate at the segment end.</param>
        /// <param name="b1">The interpolated coordinate at the segment start.</param>
        /// <param name="b2">The interpolated coordinate at the segment end.</param>
        /// <returns>The limit, or NaN where it is not defined.</returns>
        /// <remarks>
        /// The fraction f = (a − a1)/(a2 − a1) is 0 at a1 and 1 at a2; for a finite a it tends to 1 when a1 is infinite
        /// and a2 finite, and to 0 in the mirror case. The result is then b1 at f = 0 and b2 at f = 1, and inside the
        /// segment the infinite end when exactly one of b1 and b2 is infinite, as the linear form tends to it for every
        /// interior f. Outside the segment (f &lt; 0 or f > 1, an extrapolation), a segment that is infinite at both ends of
        /// either coordinate with opposite signs, and a NaN input have no single limit and stay NaN. The transforms produce no
        /// infinity for finite coordinates: StandardZ is finite at 0 (about −38.5) and at 1 (about 8.2), and Log10 clamps
        /// its argument to 1E-16. Only an infinite coordinate of the data reaches this method.
        /// </remarks>
        internal static double InfiniteEndpointLimit(double a, double a1, double a2, double b1, double b2)
        {
            if (double.IsNaN(a) || double.IsNaN(a1) || double.IsNaN(a2) || double.IsNaN(b1) || double.IsNaN(b2)) return double.NaN;
            double f;
            if (a == a1) f = 0d;
            else if (a == a2) f = 1d;
            else if (double.IsInfinity(a1) && double.IsInfinity(a2)) return double.NaN;
            else if (double.IsInfinity(a1)) f = double.IsInfinity(a) ? 0d : 1d;
            else if (double.IsInfinity(a2)) f = double.IsInfinity(a) ? 1d : 0d;
            else f = (a - a1) / (a2 - a1);
            // Outside the segment (extrapolation) the limit can take either sign, so it is left undefined.
            if (!(f >= 0d && f <= 1d)) return double.NaN;
            if (f == 0d) return b1;
            if (f == 1d) return b2;
            bool infinite1 = double.IsInfinity(b1), infinite2 = double.IsInfinity(b2);
            if (infinite1 && infinite2) return b1 == b2 ? b1 : double.NaN;
            if (infinite1) return b1;
            if (infinite2) return b2;
            return b1 + f * (b2 - b1);
        }

        /// <summary>
        /// Returns the value whose base-10 logarithm was interpolated between two stored values.
        /// </summary>
        /// <param name="logValue">The interpolated logarithm.</param>
        /// <param name="start">The stored value at the segment start.</param>
        /// <param name="end">The stored value at the segment end.</param>
        /// <returns>The stored value of a flat segment; otherwise, ten to the power <paramref name="logValue"/>.</returns>
        /// <remarks>
        /// Ten to the power of a rounded logarithm can differ from the value in the last digit, so a flat segment returns
        /// its stored value. Below 1E-16, where <see cref="Tools.Log10(double)"/> holds its argument, the floor is returned.
        /// </remarks>
        internal static double InverseLogarithm(double logValue, double start, double end)
        {
            return start == end && start >= 1E-16 && !double.IsNaN(logValue) ? start : Math.Pow(10d, logValue);
        }

        /// <summary>
        /// Given a value (x or y) returns the interpolated value (y or x).
        /// </summary>
        /// <param name="value"> The value to be interpolated. </param>
        /// <param name="index">The zero-based index of the lower bound of the interpolation interval.</param>
        /// <param name="givenX"> Optional boolean if the given value is an x value. Default is set to true.</param>
        /// <param name="xTransform">Optional. Transform for the x values. Default = None.</param>
        /// <param name="yTransform">Optional. Transform for the y values. Default = None.</param>
        /// <returns> The interpolated value.</returns>
        private double BaseInterpolate(double value, int index, bool givenX = true, Transform xTransform = Transform.None, Transform yTransform = Transform.None)
        {
            // An infinite coordinate gives NaN in the linear formula; InfiniteEndpointLimit replaces it by its limit
            // inside the segment.

            double x = givenX ? value : 0, y = givenX ? 0 : value, x1 = 0, x2 = 0, y1 = 0, y2 = 0;
            int lo = index, hi = index + 1;

            // Get X transform
            if (xTransform == Transform.None)
            {
                x1 = _ordinates[lo].X;
                x2 = _ordinates[hi].X;
            }
            else if (xTransform == Transform.Logarithmic)
            {
                x = Tools.Log10(x);
                x1 = Tools.Log10(_ordinates[lo].X);
                x2 = Tools.Log10(_ordinates[hi].X);
            }
            else if (xTransform == Transform.NormalZ)
            {
                x = Normal.StandardZ(x);
                x1 = Normal.StandardZ(_ordinates[lo].X);
                x2 = Normal.StandardZ(_ordinates[hi].X);
            }

            // Get Y transform
            if (yTransform == Transform.None)
            {
                y1 = _ordinates[lo].Y;
                y2 = _ordinates[hi].Y;
            }
            else if (yTransform == Transform.Logarithmic)
            {
                y = Tools.Log10(y);
                y1 = Tools.Log10(_ordinates[lo].Y);
                y2 = Tools.Log10(_ordinates[hi].Y);
            }
            else if (yTransform == Transform.NormalZ)
            {
                y = Normal.StandardZ(y);
                y1 = Normal.StandardZ(_ordinates[lo].Y);
                y2 = Normal.StandardZ(_ordinates[hi].Y);
            }

            // interpolate
            if (givenX)
            {
                // Check for division by zero
                if ((x2 - x1) == 0)
                {
                    y = y1;
                }
                else
                {
                    y = y1 + (x - x1) / (x2 - x1) * (y2 - y1);
                }
                if (double.IsNaN(y)) y = InfiniteEndpointLimit(x, x1, x2, y1, y2);
                //
                if (yTransform == Transform.None)
                {
                    return y;
                }
                else if (yTransform == Transform.Logarithmic)
                {
                    return InverseLogarithm(y, _ordinates[lo].Y, _ordinates[hi].Y);
                }
                else if (yTransform == Transform.NormalZ)
                {
                    return Normal.StandardCDF(y);
                }
            }
            else
            {
                // Check for division by zero
                if ((y2 - y1) == 0)
                {
                    x = x1;
                }
                else
                {
                    x = x1 + (y - y1) / (y2 - y1) * (x2 - x1);
                }
                if (double.IsNaN(x)) x = InfiniteEndpointLimit(y, y1, y2, x1, x2);
                //
                if (xTransform == Transform.None)
                {
                    return x;
                }
                else if (xTransform == Transform.Logarithmic)
                {
                    return InverseLogarithm(x, _ordinates[lo].X, _ordinates[hi].X);
                }
                else if (xTransform == Transform.NormalZ)
                {
                    return Normal.StandardCDF(x);
                }
            }

            // return NaN if this point is reached
            return double.NaN;

        }

        /// <summary>
        /// Interpolate y from x.
        /// </summary>
        /// <param name="x">The x value. </param>
        /// <param name="xTransform">Optional. Transform for the x values. Default = None.</param>
        /// <param name="yTransform">Optional. Transform for the y values. Default = None.</param>
        /// <returns> The interpolated value.</returns>
        /// <remarks>
        /// Out-of-range lookups hold the boundary ordinate; the four-argument overload can
        /// extrapolate instead.
        /// </remarks>
        public double GetYFromX(double x, Transform xTransform = Transform.None, Transform yTransform = Transform.None)
        {
            return GetYFromX(x, xTransform, yTransform, ExtrapolationSides.None);
        }

        /// <summary>
        /// Interpolate y from x, extrapolating on the requested sides of the x-range.
        /// </summary>
        /// <param name="x">The x value. </param>
        /// <param name="xTransform">Transform for the x values.</param>
        /// <param name="yTransform">Transform for the y values.</param>
        /// <param name="extrapolation">
        /// The sides of the x-range on which an out-of-range lookup extends the boundary segment
        /// linearly in the configured transform space rather than holding the boundary ordinate.
        /// None holds the endpoint value.
        /// </param>
        /// <returns> The interpolated value.</returns>
        /// <remarks>
        /// Sides are defined in value space regardless of the sort orientation: Below is beyond the
        /// minimum x and Above beyond the maximum. Exactly at an endpoint the boundary ordinate is
        /// returned unchanged, a single-point table always holds, and a plateau (equal boundary
        /// ordinates in transform space) extends at slope zero. Extrapolation extends the boundary
        /// segment in the configured transform space, so the lookup value must lie in the x
        /// transform's domain: a NormalZ x-transform throws for lookups outside the unit interval,
        /// and a Logarithmic x-transform returns NaN for negative lookups and treats values below
        /// 1E-16 as 1E-16. Extrapolation on an untransformed axis is unbounded, so a caller holding
        /// a bounded quantity such as a probability must clamp the result or use the NormalZ
        /// transform, which is bounded by construction.
        /// </remarks>
        /// <exception cref="ArgumentOutOfRangeException">
        /// Thrown when extrapolation is requested through a NormalZ x-transform and the lookup
        /// value lies outside the unit interval.
        /// </exception>
        public double GetYFromX(double x, Transform xTransform, Transform yTransform, ExtrapolationSides extrapolation)
        {
            if (Count == 0) return double.NaN;
            if (OrderX == SortOrder.None)
                throw new Exception("Interpolation requires the x-values to be ascending or descending.");

            // First see if value is out of range
            if (Count == 1) return _ordinates[0].Y;
            if ((OrderX == SortOrder.Ascending && x <= _ordinates[0].X) || (OrderX == SortOrder.Descending && x >= _ordinates[0].X))
            {
                // Index 0 is the minimum x when ascending and the maximum when descending.
                var side = OrderX == SortOrder.Ascending ? ExtrapolationSides.Below : ExtrapolationSides.Above;
                if ((extrapolation & side) != 0 && x != _ordinates[0].X)
                    return BaseInterpolate(x, 0, true, xTransform, yTransform);
                return _ordinates[0].Y;
            }
            if ((OrderX == SortOrder.Ascending && x >= _ordinates[Count - 1].X) || (OrderX == SortOrder.Descending && x <= _ordinates[Count - 1].X))
            {
                var side = OrderX == SortOrder.Ascending ? ExtrapolationSides.Above : ExtrapolationSides.Below;
                if ((extrapolation & side) != 0 && x != _ordinates[Count - 1].X)
                    return BaseInterpolate(x, Count - 2, true, xTransform, yTransform);
                return _ordinates[Count - 1].Y;
            }

            // Interpolate
            return BaseInterpolate(x, SearchX(x), true, xTransform, yTransform);
        }

        /// <summary>
        /// Interpolate x from y.
        /// </summary>
        /// <param name="y">The y value. </param>
        /// <param name="xTransform">Optional. Transform for the x values. Default = None.</param>
        /// <param name="yTransform">Optional. Transform for the y values. Default = None.</param>
        /// <returns> The interpolated value.</returns>
        /// <remarks>
        /// Out-of-range lookups hold the boundary ordinate; the four-argument overload can
        /// extrapolate instead. When y equals the value of a flat stretch (tied y values) the
        /// result is not unique: the smart search returns the last x of an interior stretch but
        /// the first x of a stretch at the start of the table, and the sequential search can
        /// return a different end depending on <see cref="YSearchStart"/>.
        /// </remarks>
        public double GetXFromY(double y, Transform xTransform = Transform.None, Transform yTransform = Transform.None)
        {
            return GetXFromY(y, xTransform, yTransform, ExtrapolationSides.None);
        }

        /// <summary>
        /// Interpolate x from y, extrapolating on the requested sides of the y-range.
        /// </summary>
        /// <param name="y">The y value. </param>
        /// <param name="xTransform">Transform for the x values.</param>
        /// <param name="yTransform">Transform for the y values.</param>
        /// <param name="extrapolation">
        /// The sides of the y-range on which an out-of-range lookup extends the boundary segment
        /// linearly in the configured transform space rather than holding the boundary ordinate.
        /// None holds the endpoint value.
        /// </param>
        /// <returns> The interpolated value.</returns>
        /// <remarks>
        /// Sides are defined in value space regardless of the sort orientation: Below is beyond the
        /// minimum y and Above beyond the maximum. Exactly at an endpoint the boundary ordinate is
        /// returned unchanged, a single-point table always holds, and a plateau (equal boundary
        /// ordinates in transform space) extends at slope zero. Extrapolation extends the boundary
        /// segment in the configured transform space, so the lookup value must lie in the y
        /// transform's domain: a NormalZ y-transform throws for lookups outside the unit interval,
        /// and a Logarithmic y-transform returns NaN for negative lookups and treats values below
        /// 1E-16 as 1E-16. Extrapolation on an untransformed axis is unbounded, so a caller holding
        /// a bounded quantity such as a probability must clamp the result or use the NormalZ
        /// transform, which is bounded by construction.
        /// </remarks>
        /// <exception cref="ArgumentOutOfRangeException">
        /// Thrown when extrapolation is requested through a NormalZ y-transform and the lookup
        /// value lies outside the unit interval.
        /// </exception>
        public double GetXFromY(double y, Transform xTransform, Transform yTransform, ExtrapolationSides extrapolation)
        {
            if (Count == 0) return double.NaN;
            if (OrderY == SortOrder.None)
                throw new Exception("Interpolation requires the y-values to be ascending or descending.");

            // First see if value is out of range
            if (Count == 1) return _ordinates[0].X;
            if ((OrderY == SortOrder.Ascending && y <= _ordinates[0].Y) || (OrderY == SortOrder.Descending && y >= _ordinates[0].Y))
            {
                // Index 0 is the minimum y when ascending and the maximum when descending.
                var side = OrderY == SortOrder.Ascending ? ExtrapolationSides.Below : ExtrapolationSides.Above;
                if ((extrapolation & side) != 0 && y != _ordinates[0].Y)
                    return BaseInterpolate(y, 0, false, xTransform, yTransform);
                return _ordinates[0].X;
            }
            if ((OrderY == SortOrder.Ascending && y >= _ordinates[Count - 1].Y) || (OrderY == SortOrder.Descending && y <= _ordinates[Count - 1].Y))
            {
                var side = OrderY == SortOrder.Ascending ? ExtrapolationSides.Above : ExtrapolationSides.Below;
                if ((extrapolation & side) != 0 && y != _ordinates[Count - 1].Y)
                    return BaseInterpolate(y, Count - 2, false, xTransform, yTransform);
                return _ordinates[Count - 1].X;
            }
            // Interpolate
            return BaseInterpolate(y, SearchY(y), false, xTransform, yTransform);
        }

        /// <summary>
        /// Interpolate y-values from a list of x-values.
        /// </summary>
        /// <param name="xValues">The list of x-values.</param>
        /// <param name="xTransform">Optional. Transform for the x values. Default = None.</param>
        /// <param name="yTransform">Optional. Transform for the y values. Default = None.</param>
        /// <returns>An array of interpolated values.</returns>
        public double[] GetYFromX(IList<double> xValues, Transform xTransform = Transform.None, Transform yTransform = Transform.None)
        {
            return GetYFromX(xValues, xTransform, yTransform, ExtrapolationSides.None);
        }

        /// <summary>
        /// Interpolate y-values from a list of x-values, extrapolating on the requested sides of the x-range.
        /// </summary>
        /// <param name="xValues">The list of x-values.</param>
        /// <param name="xTransform">Transform for the x values.</param>
        /// <param name="yTransform">Transform for the y values.</param>
        /// <param name="extrapolation">The sides of the x-range on which out-of-range lookups extrapolate. None holds the endpoint value.</param>
        /// <returns>An array of interpolated values.</returns>
        /// <remarks>
        /// Each element is looked up with the scalar
        /// <see cref="GetYFromX(double, Transform, Transform, ExtrapolationSides)"/> overload, whose
        /// extrapolation semantics apply per element.
        /// </remarks>
        public double[] GetYFromX(IList<double> xValues, Transform xTransform, Transform yTransform, ExtrapolationSides extrapolation)
        {
            var result = new double[xValues.Count];
            for (int i = 0; i < xValues.Count; i++)
                result[i] = GetYFromX(xValues[i], xTransform, yTransform, extrapolation);
            return result;
        }

        /// <summary>
        /// Interpolate x-values from a list of y-values.
        /// </summary>
        /// <param name="yValues">The list of y-values.</param>
        /// <param name="xTransform">Optional. Transform for the x values. Default = None.</param>
        /// <param name="yTransform">Optional. Transform for the y values. Default = None.</param>
        /// <returns>An array of interpolated values.</returns>
        public double[] GetXFromY(IList<double> yValues, Transform xTransform = Transform.None, Transform yTransform = Transform.None)
        {
            return GetXFromY(yValues, xTransform, yTransform, ExtrapolationSides.None);
        }

        /// <summary>
        /// Interpolate x-values from a list of y-values, extrapolating on the requested sides of the y-range.
        /// </summary>
        /// <param name="yValues">The list of y-values.</param>
        /// <param name="xTransform">Transform for the x values.</param>
        /// <param name="yTransform">Transform for the y values.</param>
        /// <param name="extrapolation">The sides of the y-range on which out-of-range lookups extrapolate. None holds the endpoint value.</param>
        /// <returns>An array of interpolated values.</returns>
        /// <remarks>
        /// Each element is looked up with the scalar
        /// <see cref="GetXFromY(double, Transform, Transform, ExtrapolationSides)"/> overload, whose
        /// extrapolation semantics apply per element.
        /// </remarks>
        public double[] GetXFromY(IList<double> yValues, Transform xTransform, Transform yTransform, ExtrapolationSides extrapolation)
        {
            var result = new double[yValues.Count];
            for (int i = 0; i < yValues.Count; i++)
                result[i] = GetXFromY(yValues[i], xTransform, yTransform, extrapolation);
            return result;
        }

        #endregion

        #region Search Methods

        /// <summary>
        /// Search for the lower bound of the interpolation interval. This method updates whether the values being searched on repeated calls are correlated, 
        /// and saves search value for future use on the next call.  
        /// </summary>
        /// <param name="x">The value to search for.</param>
        public int SearchX(double x)
        {
            int start = 0;
            if (UseSmartSearch)
            {
                start = Xcorrelated ? HuntSearchX(x) : BisectionSearchX(x);
            }
            else
            {
                start = SequentialSearchX(x);
            }
            Xcorrelated = Math.Abs(start - XSearchStart) > XdeltaStart ? false : true;
            XSearchStart = start < 0 || start >= Count ? 0 : start;
            return start;
        }

        /// <summary>
        /// Search for the lower bound of the interpolation interval. This method updates whether the values being searched on repeated calls are correlated, 
        /// and saves search value for future use on the next call.  
        /// </summary>
        /// <param name="y">The value to search for.</param>
        public int SearchY(double y)
        {
            int start = 0;
            if (UseSmartSearch)
            {
                start = Ycorrelated ? HuntSearchY(y) : BisectionSearchY(y);
            }
            else
            {
                start = SequentialSearchY(y);
            }
            Ycorrelated = Math.Abs(start - YSearchStart) > YdeltaStart ? false : true;
            YSearchStart = start < 0 || start >= Count ? 0 : start;
            return start;
        }

        /// <summary>
        /// Searches ordinates in the OrderedPairedData collection
        /// for an ordinate based on X-value and returns the zero-based index of the element.
        /// </summary>
        /// <param name="value">The X-value to locate.</param>
        /// <returns>The zero-based index of the ordinate in the collection if item is found; otherwise, a negative number that is the bitwise complement
        /// of the index of the next element that is larger than item or, if there is no larger element, the bitwise complement of the collection count.
        /// </returns>
        public int BinarySearchX(double value)
        {
            int low = 0;
            int high = _ordinates.Count - 1;
            if (OrderX == SortOrder.Ascending)
            {
                while (low <= high)
                {
                    int medianIndex = low + (high - low >> 1);
                    if (_ordinates[medianIndex].X == value)
                        return medianIndex;
                    if (_ordinates[medianIndex].X < value)
                    {
                        low = medianIndex + 1;
                    }
                    else
                    {
                        high = medianIndex - 1;
                    }
                }

                return ~low;
            }
            else
            {
                while (low <= high)
                {
                    int medianIndex = low + (high - low >> 1);
                    if (_ordinates[medianIndex].X == value)
                        return medianIndex;
                    if (_ordinates[medianIndex].X < value)
                    {
                        high = medianIndex - 1;
                    }
                    else
                    {
                        low = medianIndex + 1;
                    }
                }

                return ~low;
            }
        }

        /// <summary>
        /// Searches ordinates in the OrderedPairedData collection
        /// for an ordinate based on Y-value and returns the zero-based index of the element.
        /// </summary>
        /// <param name="value">The Y-value to locate.</param>
        /// <returns>The zero-based index of the ordinate in the collection if item is found; otherwise, a negative number that is the bitwise complement
        /// of the index of the next element that is larger than item or, if there is no larger element, the bitwise complement of the collection count.
        /// </returns>
        public int BinarySearchY(double value)
        {
            int low = 0;
            int high = _ordinates.Count - 1;
            if (OrderY == SortOrder.Ascending)
            {
                while (low <= high)
                {
                    int medianIndex = low + (high - low >> 1);
                    if (_ordinates[medianIndex].Y == value)
                        return medianIndex;
                    if (_ordinates[medianIndex].Y < value)
                    {
                        low = medianIndex + 1;
                    }
                    else
                    {
                        high = medianIndex - 1;
                    }
                }

                return ~low;
            }
            else
            {
                while (low <= high)
                {
                    int medianIndex = low + (high - low >> 1);
                    if (_ordinates[medianIndex].Y == value)
                        return medianIndex;
                    if (_ordinates[medianIndex].Y < value)
                    {
                        high = medianIndex - 1;
                    }
                    else
                    {
                        low = medianIndex + 1;
                    }
                }

                return ~low;
            }
        }
        /// <summary>
        /// Searches for the lower bound of the location of a value using a sequential search method.
        /// </summary>
        /// <param name="x">The value to search for.</param>
        public int SequentialSearchX(double x)
        {
            int jl = XSearchStart;
            if ((OrderX == SortOrder.Ascending && x < _ordinates[0].X) ||
                (OrderX == SortOrder.Descending && x > _ordinates[0].X))
            {
                return 0;
            }
            else if ((OrderX == SortOrder.Ascending && x > _ordinates[Count - 1].X) ||
                        (OrderX == SortOrder.Descending && x < _ordinates[Count - 1].X))
            {
                return Count - 2;
            }
            else if ((OrderX == SortOrder.Ascending && x < _ordinates[XSearchStart].X) ||
                        (OrderX == SortOrder.Descending && x > _ordinates[XSearchStart].X))
            {
                jl = 0;
            }
            for (int i = jl; i < Count; i++)
            {
                if ((OrderX == SortOrder.Ascending && x <= _ordinates[i].X) ||
                    (OrderX == SortOrder.Descending && x >= _ordinates[i].X))
                {
                    jl = i - 1;
                    break;
                }
            }
            return jl;
        }

        /// <summary>
        /// Searches for the lower bound of the location of a value using a sequential search method.
        /// </summary>
        /// <param name="y">The value to search for.</param>
        public int SequentialSearchY(double y)
        {
            int jl = YSearchStart;
            if ((OrderY == SortOrder.Ascending && y < _ordinates[0].Y) ||
                (OrderY == SortOrder.Descending && y > _ordinates[0].Y))
            {
                return 0;
            }
            else if ((OrderY == SortOrder.Ascending && y > _ordinates[Count - 1].Y) ||
                        (OrderY == SortOrder.Descending && y < _ordinates[Count - 1].Y))
            {
                return Count - 2;
            }
            else if ((OrderY == SortOrder.Ascending && y < _ordinates[YSearchStart].Y) ||
                        (OrderY == SortOrder.Descending && y > _ordinates[YSearchStart].Y))
            {
                jl = 0;
            }
            for (int i = jl; i < Count; i++)
            {
                if ((OrderY == SortOrder.Ascending && y <= _ordinates[i].Y) ||
                    (OrderY == SortOrder.Descending && y >= _ordinates[i].Y))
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
        public int BisectionSearchX(double x)
        {
            int ju = Count - 1, jm, jl = 0;
            bool ascnd = OrderX == SortOrder.Ascending;
            while (ju - jl > 1)
            {
                jm = (ju + jl) >> 1;
                if (x >= _ordinates[jm].X == ascnd)
                    jl = jm;
                else
                    ju = jm;
            }
            return jl;
        }

        /// <summary>
        /// Searches for the lower bound of the location of a value using a bisection search method.
        /// </summary>
        /// <param name="y">The value to search for.</param>
        public int BisectionSearchY(double y)
        {
            int ju = Count - 1, jm, jl = 0;
            bool ascnd = OrderY == SortOrder.Ascending;
            while (ju - jl > 1)
            {
                jm = (ju + jl) >> 1;
                if (y >= _ordinates[jm].Y == ascnd)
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
        public int HuntSearchX(double x)
        {
            int jl = XSearchStart, jm, ju, inc = 1;
            bool ascnd = OrderX == SortOrder.Ascending;
            if (jl < 0 || jl > Count - 1)
            {
                jl = 0;
                ju = Count - 1;
            }
            else
            {
                if (x >= _ordinates[jl].X == ascnd)
                {
                    for (; ; )
                    {
                        ju = jl + inc;
                        if (ju >= Count - 1) { ju = Count - 1; break; }
                        else if (x < _ordinates[ju].X == ascnd) break;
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
                        else if (x >= _ordinates[jl].X == ascnd) break;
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
                if (x >= _ordinates[jm].X == ascnd)
                    jl = jm;
                else
                    ju = jm;
            }
            return jl;
        }

        /// <summary>
        /// Searches for the lower bound of the location of a value using a hunt search method.
        /// </summary>
        /// <param name="y">The value to search for.</param>
        public int HuntSearchY(double y)
        {
            int jl = YSearchStart, jm, ju, inc = 1;
            bool ascnd = OrderY == SortOrder.Ascending;
            if (jl < 0 || jl > Count - 1)
            {
                jl = 0;
                ju = Count - 1;
            }
            else
            {
                if (y >= _ordinates[jl].Y == ascnd)
                {
                    for (; ; )
                    {
                        ju = jl + inc;
                        if (ju >= Count - 1) { ju = Count - 1; break; }
                        else if (y < _ordinates[ju].Y == ascnd) break;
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
                        else if (y >= _ordinates[jl].Y == ascnd) break;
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
                if (y >= _ordinates[jm].Y == ascnd)
                    jl = jm;
                else
                    ju = jm;
            }
            return jl;
        }

        #endregion

        #region Line Simplification

        /// <summary>
        /// The Douglas Peucker algorithm that decimates a curve composed of line segments to a similar curve with fewer points.
        /// </summary>
        /// <param name="tolerance"> Tolerance to remove points. Higher tolerance will remove more points.</param>
        /// <returns> An OrderedPairedData object that has been simplified according to the algorithm and tolerance level. </returns>
        public OrderedPairedData DouglasPeuckerSimplify(double tolerance)
        {
            List<Ordinate> ordinates = new List<Ordinate>();
            var ints = DouglasPeuckerReduction(tolerance);
            for (int i = 0; i < ints.Count; i++)
                ordinates.Add(new Ordinate(_ordinates[ints[i]].X, _ordinates[ints[i]].Y));

            return new OrderedPairedData(ordinates, StrictX, OrderX, StrictY, OrderY);
        }

        /// <summary>
        /// Helper function for DouglasPeuckerSimplfy().
        /// </summary>
        /// <remarks>
        /// <b> References: </b>
        /// <see href="http://www.codeproject.com/Articles/18936/A-Csharp-Implementation-of-Douglas-Peucker-Line-Ap"/>
        /// </remarks>
        /// <param name="tolerance">Tolerance to remove points. Higher tolerance will remove more points.</param>
        /// <returns>
        /// A list of indexes to keep for the simplified x and y values of a line.
        /// </returns>
        private List<int> DouglasPeuckerReduction(double tolerance)
        {
            List<int> reducedPointIndexes = new List<int>();
            if (_ordinates == null) { return reducedPointIndexes; }
            if (_ordinates.Count() < 3 | tolerance <= 0)
            {
                for (int i = 0; i <= _ordinates.Count() - 1; i++) { reducedPointIndexes.Add(i); }
                return reducedPointIndexes;
            }

            int firstPoint = 0;
            int lastPoint = _ordinates.Count() - 1;
            reducedPointIndexes = new List<int> { firstPoint, lastPoint };
            DouglasPeuckerReduction(firstPoint, lastPoint, tolerance, ref reducedPointIndexes);
            reducedPointIndexes.Sort();
            return reducedPointIndexes;

        }

        /// <summary>
        /// Helper function for DouglasPeuckerSimplfy()
        /// </summary>
        /// <param name="firstPoint"> The first ordinate in the OrderedPairedData object .</param>
        /// <param name="lastPoint"> The last ordinate in the OrderedPairedData object. </param>
        /// <param name="tolerance"> Tolerance to remove points. Higher tolerance will remove more points. </param>
        /// <param name="pointIndexesToKeep"> The list of simplified points to keep </param>
        private void DouglasPeuckerReduction(int firstPoint, int lastPoint, double tolerance, ref List<int> pointIndexesToKeep)
        {

            double maxDistance = 0;
            int indexFarthest = 0;
            double distance;

            if (firstPoint != (lastPoint - 1))
            {
                for (int index = firstPoint; index <= lastPoint - 1; index++)
                {
                    distance = PerpendicularDistance(_ordinates[firstPoint].X, _ordinates[firstPoint].Y, _ordinates[lastPoint].X, _ordinates[lastPoint].Y, _ordinates[index].X, _ordinates[index].Y);
                    if (distance > maxDistance)
                    {
                        maxDistance = distance;
                        indexFarthest = index;
                    }
                }
            }

            if (maxDistance > tolerance & indexFarthest != 0)
            {
                pointIndexesToKeep.Add(indexFarthest);
                DouglasPeuckerReduction(firstPoint, indexFarthest, tolerance, ref pointIndexesToKeep);
                DouglasPeuckerReduction(indexFarthest, lastPoint, tolerance, ref pointIndexesToKeep);
            }

        }

        /// <summary>
        /// Calculates the distance of a point from a given line using 3 given points to form a triangle.
        /// </summary>
        /// <param name="aX"> The first point's x value.</param>
        /// <param name="aY"> The first point's y value. </param>
        /// <param name="bX"> The second point's x value. </param>
        /// <param name="bY"> The second point's y value. </param>
        /// <param name="cX"> The third point's x value. </param>
        /// <param name="cY"> The third point's y value. </param>
        /// <returns> The distance between the point and the curve. </returns>
        private double PerpendicularDistance(double aX, double aY, double bX, double bY, double cX, double cY)
        {
            // Area = |(1/2)(x1y2 + x2y3 + x3y1 - x2y1 - x3y2 - x1y3)|   *Area of triangle
            // Base = v((x1-x2)²+(x1-x2)²)                               *Base of Triangle
            // Area = 0.5*Base*H                                         *Solve for height
            // Height = Area/.5/Base

            double area = Math.Abs((aX * bY + bX * cY + cX * aY - bX * aY - cX * bY - aX * cY) * 0.5);
            double triangleBase = Math.Pow(Math.Pow(aX - bX, 2) + Math.Pow(aY - bY, 2), 0.5);
            // A segment whose endpoints coincide has no base to divide by (0/0 = NaN); the distance
            // degenerates to the point-to-endpoint distance, matching the guarded formula in
            // LineSimplification.PerpendicularDistance.
            if (triangleBase == 0d)
                return Math.Pow(Math.Pow(cX - aX, 2) + Math.Pow(cY - aY, 2), 0.5);
            return area * 2 / triangleBase;
        }

        /// <summary>
        /// The Visvaligam-Whyatt algorithm that decimates a curve composed of line segments to a similar curve with fewer points.
        /// </summary>
        /// <remarks>
        /// <b> Reference: </b>
        /// <see href="http://bost.ocks.org/mike/simplify/"/>
        /// </remarks>
        /// <param name="numToKeep"> The number of points to keep for the simplified curve. </param>
        /// <returns> An OrderedPairedData object that has been simplified according to the algorithm and given number of points to keep.</returns>
        public OrderedPairedData VisvaligamWhyattSimplify(int numToKeep)
        {
            List<Ordinate> ordinates = new List<Ordinate>(_ordinates);

            int removeLimit = ordinates.Count - numToKeep;
            int minIndex;
            double minArea;
            double tmpArea;

            for (int i = 0; i < removeLimit; i++)
            {
                minIndex = 1;
                minArea = TriangleArea(ordinates[0], ordinates[1], ordinates[2]);
                for (int j = 2; j <= ordinates.Count - 2; j++)
                {
                    tmpArea = TriangleArea(ordinates[j - 1], ordinates[j], ordinates[j + 1]);
                    if (tmpArea < minArea)
                    {
                        minIndex = j;
                        minArea = tmpArea;
                    }
                }
                ordinates.RemoveAt(minIndex);
            }

            return new OrderedPairedData(ordinates, StrictX, OrderX, StrictY, OrderY);
        }

        /// <summary>
        /// Calculates the triangle area between 3 points
        /// </summary>
        /// <param name="point1"> First point or vertex.</param>
        /// <param name="point2"> Second point or vertex.</param>
        /// <param name="point3"> Third point or vertex.</param>
        /// <returns> The area of the triangle formed by the three given points.</returns>
        private double TriangleArea(Ordinate point1, Ordinate point2, Ordinate point3)
        {
            return Math.Abs((point1.X * point2.Y + point2.X * point3.Y + point3.X * point1.Y - point2.X * point1.Y - point3.X * point2.Y - point1.X * point3.Y) * 0.5);
        }

        /// <summary>
        /// The Lang algorithm that decimates a curve composed of line segments to a similar curve with fewer points.
        /// </summary>
        /// <param name="tolerance"> Tolerance to remove points. Higher tolerance will remove more points. </param>
        /// <param name="lookAhead"> How many points to look ahead at. This defines the search region that the tolerance is used on.</param>
        /// <returns> An OrderedPairedData object that has been simplified according to the algorithm, given tolerance, 
        /// and number of points in the search region.</returns>
        public OrderedPairedData LangSimplify(double tolerance, int lookAhead)
        {
            if (_ordinates == null) return this;
            // The guarded return is a distinct object, matching the other simplifiers' contract
            // that the result never aliases the receiver.
            if (lookAhead <= 1 || tolerance <= 0)
                return Clone();

            List<Ordinate> ordinates = new List<Ordinate>();

            int count = _ordinates.Count;
            int offset;
            if (lookAhead > count - 1)
                lookAhead = count - 1;
            ordinates.Add(_ordinates[0]);

            for (int i = 0; i < count; i++)
            {
                // The clamp must fire at the exact tail boundary too (i + lookAhead == count):
                // an unclamped look-ahead there falls through RecursiveTolerance's own range guard
                // unreduced and overshoots the final ordinate, silently dropping the curve's
                // last point.
                if (i + lookAhead >= count)
                    lookAhead = count - i - 1;

                offset = RecursiveTolerance(i, lookAhead, tolerance);

                if ((offset > 0) & (i + offset < _ordinates.Count))
                {
                    ordinates.Add(new Ordinate(_ordinates[i + offset].X, _ordinates[i + offset].Y));
                    i += offset - 1;
                }
            }

            return new OrderedPairedData(ordinates, StrictX, OrderX, StrictY, OrderY);
        }

        /// <summary>
        /// Helper function for LangSimplfy() that helps select which points to keep for the simplified curve
        /// </summary>
        /// <param name="i"> The index in the list of ordinates the algorithm is currently on</param>
        /// <param name="lookAhead"> How many points to look ahead at. This defines the search region that the tolerance is used on.</param>
        /// <param name="tolerance"> Tolerance to remove points. Higher tolerance will remove more points. </param>
        /// <returns> An index to in the ordinate  list to look at next.</returns>
        private int RecursiveTolerance(int i, int lookAhead, double tolerance)
        {
            int n = lookAhead;
            double angle;

            var cp = _ordinates[i];

            if (i + n < _ordinates.Count)
            {
                var v1 = new Ordinate(_ordinates[i + n].X - cp.X, _ordinates[i + n].Y - cp.Y);

                for (int j = 1; j <= n; j++)
                {
                    var clp = _ordinates[i + j];

                    var v2 = new Ordinate(clp.X - cp.X, clp.Y - cp.Y);

                    angle = Math.Acos((v1.X * v2.X + v1.Y * v2.Y) / (Math.Sqrt(v1.Y * v1.Y + v1.X * v1.X) * Math.Sqrt(v2.Y * v2.Y + v2.X * v2.X)));

                    if (double.IsNaN(angle) || double.IsInfinity(angle)) angle = 0;

                    double lH = Math.Sqrt((clp.X - cp.X) * (clp.X - cp.X) + (clp.Y - cp.Y) * (clp.Y - cp.Y));

                    if (Math.Sin(angle) * lH >= tolerance)
                    {
                        n -= 1;

                        if (n > 0)
                            return RecursiveTolerance(i, n, tolerance);
                        else
                            return 0;
                    }
                }
            }

            return n;
        }

        #endregion

    }
}
