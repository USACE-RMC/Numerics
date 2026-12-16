using System;
using System.Collections.Generic;
using System.Reflection;
using Microsoft.VisualStudio.TestTools.UnitTesting;
using Numerics.Data;
using Numerics.Data.Statistics;
using Numerics.Distributions;

namespace Distributions.Univariate
{
    /// <summary>
    /// Regression tests for the bitwise configuration snapshot behind the composite
    /// configuration and validation caches.
    /// </summary>
    /// <remarks>
    /// The snapshot has two switches that must stay in lockstep: the capture walk and the
    /// inline compare walk. The round-trip test guards them against drifting apart, and the
    /// reflection sweep guards the per-family scalar lists against new mutable state being
    /// added to a supported family without extending its snapshot arm.
    /// </remarks>
    [TestClass]
    public class Test_DistributionSnapshotRegressions
    {
        /// <summary>One representative, validly parameterized instance per supported family.</summary>
        /// <returns>The instances the snapshot must capture.</returns>
        private static UnivariateDistributionBase[] SupportedInstances()
        {
            return
            [
                new Normal(10, 2),
                new LogNormal() { Mu = 3, Sigma = 0.5 },
                new LnNormal() { Mu = 3, Sigma = 0.5 },
                new LogPearsonTypeIII(3, 0.4, 0.2),
                new PearsonTypeIII(100, 20, 0.4),
                new GammaDistribution(10, 4),
                new Weibull(8, 2.5),
                new Gumbel(100, 12),
                new GeneralizedExtremeValue(100, 12, 0.1),
                new GeneralizedLogistic(100, 12, 0.1),
                new GeneralizedNormal(100, 12, 0.1),
                new GeneralizedPareto(100, 12, 0.1),
                new Exponential(50, 10),
                new KappaFour(100, 12, 0.1, 0.2),
                new Uniform(2, 12),
                new Triangular(2, 5, 12),
                new Pert(2, 5, 12),
                new Deterministic(7),
                new Logistic(100, 12),
                new Cauchy(100, 12),
            ];
        }

        /// <summary>
        /// Capture succeeds for every supported family and the compare walk accepts the
        /// unchanged instance - the round trip that pins the two switches together.
        /// </summary>
        [TestMethod]
        public void CaptureAndCompare_RoundTripEveryFamily()
        {
            foreach (var distribution in SupportedInstances())
            {
                var snapshot = DistributionSnapshot.TryCapture(distribution);
                Assert.IsNotNull(snapshot, distribution.GetType().Name + " must be capturable.");
                Assert.IsTrue(snapshot.Matches(distribution), distribution.GetType().Name + " must match its own capture.");
            }
        }

        /// <summary>
        /// A table is captured only when the owner asks for it. Every setting and every entry of both arrays, also one
        /// changed in place, is part of the snapshot.
        /// </summary>
        [TestMethod]
        public void Capture_Table_HoldsEverySettingAndEntry()
        {
            double[] x = [10, 20, 40], p = [0.1, 0.5, 0.9];
            var table = new EmpiricalDistribution(x, p);
            Assert.IsNull(DistributionSnapshot.TryCapture(table));
            Assert.IsNull(DistributionSnapshot.TryCapture(new CompetingRisks([table, new Normal(20, 5)])));
            Assert.IsNotNull(DistributionSnapshot.TryCapture(new CompetingRisks([table, new Normal(20, 5)]), allowTables: true));

            var snapshot = DistributionSnapshot.TryCapture(table, allowTables: true)!;
            Assert.IsTrue(snapshot.Matches(table));
            Assert.IsTrue(snapshot.Matches(new EmpiricalDistribution([10, 20, 40], [0.1, 0.5, 0.9])));
            Assert.IsFalse(snapshot.Matches(new EmpiricalDistribution([10, 20, 41], [0.1, 0.5, 0.9])));
            Assert.IsFalse(snapshot.Matches(new EmpiricalDistribution([10, 20, 40], [0.1, 0.6, 0.9])));
            Assert.IsFalse(snapshot.Matches(new EmpiricalDistribution([10, 20], [0.1, 0.5])));
            table.XTransform = Transform.Logarithmic;
            Assert.IsFalse(snapshot.Matches(table));
            table.XTransform = Transform.None;
            table.ProbabilityTransform = Transform.None;
            Assert.IsFalse(snapshot.Matches(table));
            table.ProbabilityTransform = Transform.NormalZ;
            table.Extrapolation = ExtrapolationSides.Above;
            Assert.IsFalse(snapshot.Matches(table));
            table.Extrapolation = ExtrapolationSides.None;
            Assert.IsTrue(snapshot.Matches(table));
            table.XValuesForSnapshot[1] = 21;
            Assert.IsFalse(snapshot.Matches(table));
        }

        /// <summary>
        /// A table holds its first and last probability outside its rows. Dependent competing risks must combine those
        /// held probabilities there, and not jump to zero or one at the end of the shortest table.
        /// </summary>
        /// <param name="dependency">The dependency.</param>
        [TestMethod]
        [DataRow(Probability.DependencyType.PerfectlyPositive)]
        [DataRow(Probability.DependencyType.PerfectlyNegative)]
        [DataRow(Probability.DependencyType.CorrelationMatrix)]
        public void DependentCompetingRisks_HoldTheTablesEnds(Probability.DependencyType dependency)
        {
            static EmpiricalDistribution Table(double[] x, double[] p) => new(x, p) { ProbabilityTransform = Transform.None };
            CompetingRisks Risks(bool minimum) => new([Table([40, 60, 67], [0.05, 0.3, 0.6]), Table([50, 70], [0.1, 0.3])])
            {
                MinimumOfRandomVariables = minimum,
                Dependency = dependency,
                CorrelationMatrix = new double[,] { { 1, 0.5 }, { 0.5, 1 } },
            };
            foreach (bool minimum in new[] { true, false })
            {
                var risks = Risks(minimum);
                // Continuous across every table end, and constant beyond the last
                foreach (double end in new[] { 40d, 50d, 67d, 70d })
                    Assert.AreEqual(risks.CDF(end - 1E-9), risks.CDF(end + 1E-9), 1E-7, $"minimum {minimum}, at {end}");
                Assert.AreEqual(risks.CDF(70d), risks.CDF(1000d), 1E-12);
                Assert.AreEqual(risks.CDF(40d), risks.CDF(0d), 1E-12);
                Assert.IsTrue(risks.CDF(1000d) is > 0d and < 1d);
            }
            if (dependency == Probability.DependencyType.PerfectlyPositive)
            {
                Assert.AreEqual(0.6, Risks(true).CDF(67.1), 1E-12);
                Assert.AreEqual(0.1, Risks(true).CDF(10d), 1E-12);
                Assert.AreEqual(0.3, Risks(false).CDF(1000d), 1E-12);
                Assert.AreEqual(0.05, Risks(false).CDF(10d), 1E-12);
            }
        }

        /// <summary>
        /// The inverse CDF of a combination of tables that extrapolate goes as far as its tables do, with and without the
        /// tabulated CDF, and agrees with the CDF there.
        /// </summary>
        /// <param name="rule">The combination.</param>
        /// <param name="extrapolation">The extrapolation of the tables.</param>
        [TestMethod]
        [DataRow("mixture", ExtrapolationSides.Both)]
        [DataRow("largest", ExtrapolationSides.Both)]
        [DataRow("smallest", ExtrapolationSides.Both)]
        [DataRow("dependent", ExtrapolationSides.Both)]
        [DataRow("mixture", ExtrapolationSides.None)]
        [DataRow("largest", ExtrapolationSides.None)]
        public void InverseCDF_GoesAsFarAsTheTables(string rule, ExtrapolationSides extrapolation)
        {
            EmpiricalDistribution Table(double[] x, double[] p) => new(x, p) { ProbabilityTransform = Transform.NormalZ, Extrapolation = extrapolation };
            UnivariateDistributionBase Combine()
            {
                UnivariateDistributionBase[] tables = [Table([10, 40, 90], [0.1, 0.6, 0.99]), Table([20, 50, 90], [0.05, 0.5, 0.98])];
                return rule == "mixture"
                    ? new Mixture([0.5, 0.5], tables) { ProbabilityTransform = Transform.NormalZ }
                    : new CompetingRisks(tables)
                    {
                        MinimumOfRandomVariables = rule == "smallest",
                        Dependency = rule == "dependent" ? Probability.DependencyType.PerfectlyPositive : Probability.DependencyType.Independent,
                        ProbabilityTransform = Transform.NormalZ,
                    };
            }
            var solved = Combine();
            var tabulated = Combine();
            if (tabulated is Mixture mixture) mixture.CreateEmpiricalCDF();
            if (tabulated is CompetingRisks risks) risks.CreateEmpiricalCDF();

            if (extrapolation == ExtrapolationSides.None)
            {
                foreach (var held in new[] { solved, tabulated })
                {
                    Assert.AreEqual(90d, held.InverseCDF(0.9999), 1E-12);
                    Assert.AreEqual(90d, held.InverseCDF(1d));
                    Assert.AreEqual(10d, held.InverseCDF(1E-12), 1E-12, "The first table can hold a value below the start of the second.");
                }
                return;
            }
            foreach (double x in new[] { 1d, 30d, 80d, 95d, 110d })
            {
                double p = solved.CDF(x);
                Assert.IsTrue(p is > 0d and < 1d);
                Assert.AreEqual(x, solved.InverseCDF(p), 1E-4, $"solved at {x}");
                Assert.AreEqual(x, tabulated.InverseCDF(p), 0.2, $"tabulated at {x}");
            }
            Assert.IsGreaterThanOrEqualTo(tabulated.InverseCDF(1d - 1E-9), tabulated.InverseCDF(1d), "The inverse does not fall at one.");
            Assert.IsLessThanOrEqualTo(tabulated.InverseCDF(1E-9), tabulated.InverseCDF(0d), "The inverse does not rise at zero.");
        }

        /// <summary>
        /// Outside the support of components that start at zero and end at one, the composite is exactly zero or one.
        /// </summary>
        [TestMethod]
        public void DependentCompetingRisks_OutsideAFullSupport_AreCertain()
        {
            foreach (var dependency in new[] { Probability.DependencyType.PerfectlyPositive, Probability.DependencyType.PerfectlyNegative })
            {
                foreach (bool minimum in new[] { true, false })
                {
                    var risks = new CompetingRisks([new Uniform(10, 20), new Uniform(15, 30)]) { MinimumOfRandomVariables = minimum, Dependency = dependency };
                    Assert.AreEqual(0d, risks.CDF(minimum ? 9d : 14d));
                    Assert.AreEqual(1d, risks.CDF(minimum ? 21d : 31d));
                }
            }
        }

        /// <summary>
        /// Dependent competing risks over a table answer as a new instance does after the table was changed.
        /// </summary>
        /// <param name="dependency">The dependency.</param>
        [TestMethod]
        [DataRow(Probability.DependencyType.PerfectlyPositive)]
        [DataRow(Probability.DependencyType.PerfectlyNegative)]
        public void DependentCompetingRisks_FollowAChangedTable(Probability.DependencyType dependency)
        {
            static EmpiricalDistribution Table() => new([10, 20, 40], [0.1, 0.5, 0.9]);
            CompetingRisks Risks(EmpiricalDistribution t) => new([t, new Normal(20, 5)]) { MinimumOfRandomVariables = false, Dependency = dependency };
            void Same(CompetingRisks expected, CompetingRisks actual)
            {
                foreach (double v in new[] { 12d, 18d, 25d, 33d })
                {
                    Assert.AreEqual(expected.CDF(v), actual.CDF(v));
                    Assert.AreEqual(expected.PDF(v), actual.PDF(v));
                }
                Assert.AreEqual(expected.InverseCDF(0.7), actual.InverseCDF(0.7));
            }

            var table = Table();
            var risks = Risks(table);
            Same(Risks(Table()), risks);

            table.ProbabilityTransform = Transform.None;
            var changed = Table();
            changed.ProbabilityTransform = Transform.None;
            Same(Risks(changed), risks);

            table.SetParameters([10d, 25d, 50d], [0.1, 0.5, 0.9]);
            changed.SetParameters([10d, 25d, 50d], [0.1, 0.5, 0.9]);
            Same(Risks(changed), risks);
        }

        /// <summary>
        /// Mutating any public settable double, int, bool, or enum property on a supported
        /// family flips the compare to a mismatch - the completeness guard for the per-family
        /// scalar lists.
        /// </summary>
        [TestMethod]
        public void Capture_EveryPublicSettableScalarFlipsTheMatch()
        {
            foreach (var distribution in SupportedInstances())
            {
                foreach (var property in MutableScalarProperties(distribution.GetType()))
                {
                    var snapshot = DistributionSnapshot.TryCapture(distribution);
                    Assert.IsNotNull(snapshot, distribution.GetType().Name + " must be capturable.");
                    object original = property.GetValue(distribution)!;
                    object mutated = Mutate(property.PropertyType, original);
                    property.SetValue(distribution, mutated);
                    try
                    {
                        Assert.IsFalse(snapshot.Matches(distribution),
                            distribution.GetType().Name + "." + property.Name + " must be part of the snapshot.");
                    }
                    finally
                    {
                        property.SetValue(distribution, original);
                    }
                    Assert.IsTrue(snapshot.Matches(distribution),
                        distribution.GetType().Name + "." + property.Name + " must match again after restoration.");
                }
            }
        }

        /// <summary>
        /// Composite trees capture recursively: mutating a nested grandchild parameter flips
        /// the root compare, and restoring it restores the match.
        /// </summary>
        [TestMethod]
        public void Capture_NestedCompositeGrandchildMutationFlipsTheRoot()
        {
            var grandchild = new Weibull(8, 2.5);
            var nested = new Mixture([0.4, 0.6], new UnivariateDistributionBase[] { grandchild, new LnNormal() { Mu = 3, Sigma = 0.5 } });
            var root = new CompetingRisks(new UnivariateDistributionBase[] { nested, new Weibull(6, 3) });

            var snapshot = DistributionSnapshot.TryCapture(root);
            Assert.IsNotNull(snapshot);
            Assert.IsTrue(snapshot.Matches(root));

            double original = grandchild.Kappa;
            grandchild.Kappa = original + 0.25;
            Assert.IsFalse(snapshot.Matches(root), "A nested grandchild mutation must flip the root compare.");
            grandchild.Kappa = original;
            Assert.IsTrue(snapshot.Matches(root), "Restoring the grandchild must restore the root match.");
        }

        /// <summary>
        /// A derived component defeats capture entirely, keeping the generic canonical-string
        /// path for owners whose components may carry live callbacks.
        /// </summary>
        [TestMethod]
        public void Capture_DerivedComponentDefeatsCapture()
        {
            var root = new Mixture([0.5, 0.5], new UnivariateDistributionBase[] { new DerivedWeibull(8, 2.5), new Weibull(6, 3) });
            Assert.IsNull(DistributionSnapshot.TryCapture(root), "A derived component must defeat capture.");
        }

        /// <summary>
        /// The competing-risks correlation matrix participates in the compare: replacing the
        /// matrix with a bitwise-identical clone still matches, while changing one entry flips it.
        /// </summary>
        [TestMethod]
        public void Capture_CorrelationMatrixEntriesParticipate()
        {
            var root = new CompetingRisks(new UnivariateDistributionBase[] { new Weibull(8, 2.5), new Weibull(6, 3) })
            {
                Dependency = Probability.DependencyType.CorrelationMatrix,
                CorrelationMatrix = new[,] { { 1d, 0.5d }, { 0.5d, 1d } },
            };
            var snapshot = DistributionSnapshot.TryCapture(root);
            Assert.IsNotNull(snapshot);
            Assert.IsTrue(snapshot.Matches(root));

            root.CorrelationMatrix = new[,] { { 1d, 0.5d }, { 0.5d, 1d } };
            Assert.IsTrue(snapshot.Matches(root), "A bitwise-identical matrix clone must still match.");
            root.CorrelationMatrix = new[,] { { 1d, 0.6d }, { 0.6d, 1d } };
            Assert.IsFalse(snapshot.Matches(root), "A changed correlation entry must flip the compare.");
        }

        /// <summary>A minimal Weibull subclass for the derived-component refusal.</summary>
        private sealed class DerivedWeibull : Weibull
        {
            /// <summary>Initializes the derived test distribution.</summary>
            /// <param name="lambda">The scale.</param>
            /// <param name="kappa">The shape.</param>
            internal DerivedWeibull(double lambda, double kappa) : base(lambda, kappa) { }
        }

        /// <summary>Enumerates the public settable scalar-like properties of a family.</summary>
        /// <param name="type">The family type.</param>
        /// <returns>The properties whose mutation must flip the snapshot compare.</returns>
        private static IEnumerable<PropertyInfo> MutableScalarProperties(Type type)
        {
            foreach (var property in type.GetProperties(BindingFlags.Public | BindingFlags.Instance))
            {
                if (property.SetMethod is null || !property.SetMethod.IsPublic) continue;
                var propertyType = property.PropertyType;
                if (propertyType != typeof(double) && propertyType != typeof(int)
                    && propertyType != typeof(bool) && !propertyType.IsEnum) continue;
                yield return property;
            }
        }

        /// <summary>Produces a valid, distinct replacement value for a scalar property.</summary>
        /// <param name="type">The property type.</param>
        /// <param name="original">The original value.</param>
        /// <returns>A value guaranteed to differ from the original.</returns>
        private static object Mutate(Type type, object original)
        {
            if (type == typeof(double))
            {
                double value = (double)original;
                return value * 1.25 + 0.375;
            }
            if (type == typeof(int)) return (int)original + 1;
            if (type == typeof(bool)) return !(bool)original;
            var values = Enum.GetValues(type);
            foreach (var candidate in values)
                if (!candidate.Equals(original)) return candidate;
            return original;
        }
    }
}
