using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Data;
using Numerics.Distributions;

namespace Distributions.Univariate
{
    /// <summary>
    /// Tests the equality operators of <see cref="UnivariateDistributionBase"/> for parameters that are not finite.
    /// </summary>
    /// <remarks>
    /// <para>
    ///     <b> Authors: </b>
    ///     Haden Smith, USACE Risk Management Center, cole.h.smith@usace.army.mil
    /// </para>
    /// </remarks>
    [TestClass]
    public class Test_UnivariateDistributionBaseEquality
    {
        /// <summary>
        /// A value that is not a number equals only another one; the same infinity equals itself. The operators,
        /// <see cref="object.Equals(object)"/> and both argument orders agree.
        /// </summary>
        /// <param name="left">The mean of the first distribution.</param>
        /// <param name="right">The mean of the second distribution.</param>
        /// <param name="expected">Whether the two are equal.</param>
        [TestMethod]
        [DataRow(10d, 10d, true)]
        [DataRow(10d, 11d, false)]
        [DataRow(double.NaN, 10d, false)]
        [DataRow(double.NaN, double.NaN, true)]
        [DataRow(double.NaN, double.PositiveInfinity, false)]
        [DataRow(double.PositiveInfinity, double.PositiveInfinity, true)]
        [DataRow(double.NegativeInfinity, double.NegativeInfinity, true)]
        [DataRow(double.PositiveInfinity, double.NegativeInfinity, false)]
        [DataRow(double.PositiveInfinity, 10d, false)]
        public void Test_ParametersThatAreNotFinite(double left, double right, bool expected)
        {
            UnivariateDistributionBase a = new Normal(left, 2);
            UnivariateDistributionBase b = new Normal(right, 2);

            Assert.AreEqual(expected, a == b);
            Assert.AreEqual(expected, b == a);
            Assert.AreEqual(!expected, a != b);
            Assert.AreEqual(expected, a.Equals(b));
            Assert.AreEqual(expected, b.Equals(a));
        }

        /// <summary>
        /// The same rule holds for the values and the probabilities of an empirical distribution.
        /// </summary>
        [TestMethod]
        public void Test_EmpiricalValuesThatAreNotFinite()
        {
            UnivariateDistributionBase a = new EmpiricalDistribution(new[] { 1d, 2d, 3d }, new[] { 0.1, 0.5, 0.9 });
            UnivariateDistributionBase same = new EmpiricalDistribution(new[] { 1d, 2d, 3d }, new[] { 0.1, 0.5, 0.9 });
            UnivariateDistributionBase value = new EmpiricalDistribution(new[] { 1d, double.NaN, 3d }, new[] { 0.1, 0.5, 0.9 });
            UnivariateDistributionBase probability = new EmpiricalDistribution(new[] { 1d, 2d, 3d }, new[] { 0.1, double.NaN, 0.9 });

            Assert.IsTrue(a == same);
            Assert.IsTrue(a != value);
            Assert.IsTrue(value != a);
            Assert.IsTrue(a != probability);
            Assert.IsTrue(probability != a);
        }

        /// <summary>
        /// A row of uncertain paired data whose distribution lost a parameter is not equal to the row before.
        /// </summary>
        [TestMethod]
        public void Test_UncertainOrdinate_WithAParameterThatIsNotANumber()
        {
            var before = new UncertainOrdinate(5d, new Normal(10, 2));
            var after = new UncertainOrdinate(5d, new Normal(10, double.NaN));

            Assert.IsTrue(before != after);
            Assert.IsTrue(after != before);
            Assert.IsTrue(after == new UncertainOrdinate(5d, new Normal(10, double.NaN)));
        }
    }
}
