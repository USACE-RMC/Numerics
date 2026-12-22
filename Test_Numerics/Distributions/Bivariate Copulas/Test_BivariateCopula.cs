using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Distributions;
using Numerics.Distributions.Copulas;
using Numerics.Sampling;
using System;
using System.Collections.Generic;

namespace Distributions.BivariateCopulas
{
    /// <summary>
    /// Unit tests for behavior supplied by the bivariate and Archimedean copula base classes.
    /// </summary>
    [TestClass]
    public class Test_BivariateCopula
    {
        /// <summary>
        /// A subclass that implements only the required product-copula primitives receives the
        /// finite-difference conditional and array-delegating inverse fallbacks from the base class.
        /// </summary>
        [TestMethod]
        public void Test_BaseConditionalFallbacks()
        {
            var copula = new ProductFallbackCopula();

            Assert.AreEqual(0.63d, copula.ConditionalCDF(0.37d, 0.63d), 1E-10);
            Assert.AreEqual(0.63d, copula.ConditionalCDF(0d, 0.63d), 1E-10);
            Assert.AreEqual(0.63d, copula.ConditionalCDF(1d, 0.63d), 1E-10);
            Assert.AreEqual(0.42d, copula.InverseConditionalCDF(0.37d, 0.42d), 0d);
        }

        /// <summary>
        /// Every generic Archimedean h-function returns the exact dependent-variable boundaries
        /// for an interior conditioning probability, without evaluating singular generators.
        /// </summary>
        [TestMethod]
        public void Test_ArchimedeanConditionalCDF_DependentVariableBoundaries()
        {
            var copulas = new ArchimedeanCopula[]
            {
                new AMHCopula(0.5d),
                new ClaytonCopula(2d),
                new FrankCopula(5d),
                new GumbelCopula(2d),
                new JoeCopula(2d)
            };

            foreach (ArchimedeanCopula copula in copulas)
            {
                Assert.AreEqual(0d, copula.ConditionalCDF(0.4d, 0d), 0d, copula.DisplayName);
                Assert.AreEqual(1d, copula.ConditionalCDF(0.4d, 1d), 0d, copula.DisplayName);
            }
        }

        /// <summary>
        /// Minimal product copula used to exercise the virtual base implementations directly.
        /// </summary>
        private sealed class ProductFallbackCopula : BivariateCopula
        {
            /// <inheritdoc/>
            public override CopulaType Type => CopulaType.Independence;

            /// <inheritdoc/>
            public override double ThetaMinimum => 0d;

            /// <inheritdoc/>
            public override double ThetaMaximum => 0d;

            /// <inheritdoc/>
            public override string[,] ParameterToString => new string[0, 2];

            /// <inheritdoc/>
            public override string ParameterNameShortForm => string.Empty;

            /// <inheritdoc/>
            public override string DisplayName => "Product fallback";

            /// <inheritdoc/>
            public override string ShortDisplayName => "Product";

            /// <inheritdoc/>
            public override double UpperTailDependence => 0d;

            /// <inheritdoc/>
            public override double LowerTailDependence => 0d;

            /// <inheritdoc/>
            public override int NumberOfCopulaParameters => 0;

            /// <inheritdoc/>
            public override double[] GetCopulaParameters => Array.Empty<double>();

            /// <inheritdoc/>
            public override double PDF(double u, double v) => 1d;

            /// <inheritdoc/>
            public override double CDF(double u, double v) => u * v;

            /// <inheritdoc/>
            public override double[] InverseCDF(double u, double v) => new double[] { u, v };

            /// <inheritdoc/>
            public override void SetCopulaParameters(double[] parameters)
            {
            }

            /// <inheritdoc/>
            public override double[,] ParameterConstraints(IList<double> sampleDataX, IList<double> sampleDataY)
            {
                return new double[0, 2];
            }

            /// <inheritdoc/>
            public override ArgumentOutOfRangeException ValidateParameter(double parameter, bool throwException)
            {
                return null;
            }

            /// <inheritdoc/>
            public override BivariateCopula Clone()
            {
                return new ProductFallbackCopula();
            }
        }

        /// <summary>
        /// Verifies that the generator overload of <see cref="BivariateCopula.GenerateRandomValues(int, int)"/>
        /// reproduces the seeded overload, with and without marginals, and rejects a null generator.
        /// </summary>
        [TestMethod]
        public void Test_GenerateRandomValues_GeneratorOverloadMatchesSeed()
        {
            var copula = new GumbelCopula(1.8d);
            AssertIdentical(copula.GenerateRandomValues(300, 9), copula.GenerateRandomValues(300, new MersenneTwister(9)));
            copula.MarginalDistributionX = new Normal(10d, 2d);
            copula.MarginalDistributionY = new GeneralizedExtremeValue(100d, 20d, -0.1d);
            AssertIdentical(copula.GenerateRandomValues(100, 4), copula.GenerateRandomValues(100, new MersenneTwister(4)));
            Assert.ThrowsExactly<ArgumentNullException>(() => copula.GenerateRandomValues(10, (Random)null!));
        }

        /// <summary>
        /// Asserts that two samples are identical, entry for entry.
        /// </summary>
        /// <param name="expected">The expected sample.</param>
        /// <param name="actual">The actual sample.</param>
        private static void AssertIdentical(double[,] expected, double[,] actual)
        {
            Assert.AreEqual(expected.GetLength(0), actual.GetLength(0));
            for (int i = 0; i < expected.GetLength(0); i++)
                for (int j = 0; j < 2; j++)
                    Assert.AreEqual(expected[i, j], actual[i, j], 0d);
        }

        /// <summary>
        /// At a correlation of exactly 1 or -1 the Normal and Student t copulas put all their mass on a diagonal: the
        /// density is zero off it and infinite on it, and the conditional probability steps from zero to one at it.
        /// </summary>
        [TestMethod]
        public void Test_EllipticalCopulas_PerfectCorrelationLimits()
        {
            foreach (var create in new Func<double, BivariateCopula>[] { r => new NormalCopula(r), r => new StudentTCopula(r, 4d) })
            {
                BivariateCopula positive = create(1d), negative = create(-1d);
                foreach (double u in new[] { 0.1d, 0.25d, 0.3d, 0.5d, 0.77d, 0.9d })
                {
                    string message = $"{positive.Type}, u = {u}";
                    Assert.AreEqual(double.PositiveInfinity, positive.PDF(u, u), message);
                    Assert.AreEqual(double.PositiveInfinity, negative.PDF(u, 1d - u), message);
                    Assert.AreEqual(1d, positive.ConditionalCDF(u, u), 0d, message);
                    Assert.AreEqual(1d, negative.ConditionalCDF(u, 1d - u), 0d, message);
                    foreach (double step in new[] { -0.05d, 0.05d })
                    {
                        double expected = step > 0d ? 1d : 0d;
                        Assert.AreEqual(0d, positive.PDF(u, u + step), 0d, message);
                        Assert.AreEqual(0d, negative.PDF(u, 1d - u + step), 0d, message);
                        Assert.AreEqual(expected, positive.ConditionalCDF(u, u + step), 0d, message);
                        Assert.AreEqual(expected, negative.ConditionalCDF(u, 1d - u + step), 0d, message);
                    }
                }
            }
        }
    }
}
