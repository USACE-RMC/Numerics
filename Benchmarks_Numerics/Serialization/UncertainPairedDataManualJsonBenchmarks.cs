/*
Benchmark results (2026-12-02): manual deserialization took 22-31% less time and
allocated 20-26% fewer bytes than the converter/DTO path. Both scaled approximately
linearly: from 50 to 1,000 ordinates (20x), time grew 19.6x/19.7x and allocations
grew 18.8x/19.0x for converter/manual, respectively.

Mean deserialization time per complete collection:
Ordinates | Converter (us) | Manual (us) | Saved (us) | Reduction
       10 |         10.068 |       6.972 |      3.096 |     30.7%
       50 |         43.960 |      33.793 |     10.167 |     23.1%
      100 |         87.653 |      68.255 |     19.398 |     22.1%
    1,000 |        861.161 |     665.937 |    195.224 |     22.7%

Managed bytes allocated per deserialization (not peak memory usage):
Ordinates | Converter |  Manual |   Saved | Reduction
       10 |     4,560 |   3,384 |   1,176 |     25.8%
       50 |    19,264 |  15,256 |   4,008 |     20.8%
      100 |    37,736 |  30,256 |   7,480 |     19.8%
    1,000 |   361,680 | 289,336 |  72,344 |     20.0%

Serialization has a different tradeoff. At 1,000 ordinates, manual writing took
372.252 us versus 419.043 us (11.2% less time), but allocated 272,023 versus
184,319 bytes (47.6% more). Its allocation benefit applies to deserialization.

Environment: BenchmarkDotNet 0.15.8, .NET 10.0.9 x64, Windows 11, AMD EPYC 9654
(8 logical cores exposed). Release build; one launch, five warmup iterations,
fifteen measured iterations per case, with BenchmarkDotNet's outlier filtering.
Inputs: valid ascending Normal-distribution curves with default tail validation.
Both readers receive identical prebuilt JSON; reconstruction and full validation
are timed, while fixture creation and equivalence checks are excluded. These are
warmed measurements for this distribution type, not cold-start or universal results.
Raw results: BenchmarkDotNet.Artifacts/uopd-manual-vs-converter-20261202/results/
*/
using System.Text.Json;
using BenchmarkDotNet.Attributes;
using BenchmarkDotNet.Configs;
using BenchmarkDotNet.Exporters;
using Numerics.Data;
using Numerics.Distributions;

namespace Benchmarks_Numerics.Serialization
{
    /// <summary>
    /// Compares manual and converter-based JSON persistence of valid uncertain paired data.
    /// </summary>
    [MemoryDiagnoser]
    [JsonExporterAttribute.Full]
    [GroupBenchmarksBy(BenchmarkLogicalGroupRule.ByCategory)]
    [CategoriesColumn]
    [SimpleJob(launchCount: 1, warmupCount: 5, iterationCount: 15)]
    public class UncertainPairedDataManualJsonBenchmarks
    {
        private UncertainOrderedPairedData _data = null!;
        private string _json = null!;

        /// <summary>The number of uncertain ordinates in each collection.</summary>
        [Params(10, 50, 100, 1000)]
        public int OrdinateCount { get; set; }

        /// <summary>
        /// Creates identical input for both readers and verifies their reconstructed values before measurement.
        /// </summary>
        [GlobalSetup]
        public void Setup()
        {
            _data = new UncertainOrderedPairedData(true, SortOrder.Ascending, true, SortOrder.Ascending,
                UnivariateDistributionType.Normal, capacity: OrdinateCount);
            for (int i = 0; i < OrdinateCount; i++)
                _data.Add(new UncertainOrdinate(i, new Normal(10d * i, 1)));

            _json = JsonSerializer.Serialize(_data);
            if (_json != _data.ToJson())
                throw new InvalidOperationException("Serialization paths produced different JSON.");

            Verify(JsonSerializer.Deserialize<UncertainOrderedPairedData>(_json));
            Verify(UncertainOrderedPairedData.FromJson(_json));
        }

        /// <summary>Reads the prepared JSON string using the attributed collection converter and DTOs.</summary>
        /// <returns>The reconstructed collection.</returns>
        [Benchmark(Baseline = true)]
        [BenchmarkCategory("Deserialize")]
        public UncertainOrderedPairedData? ConverterDeserialize() => JsonSerializer.Deserialize<UncertainOrderedPairedData>(_json);

        /// <summary>Reads the same JSON string directly into the collection without DTOs.</summary>
        /// <returns>The reconstructed collection.</returns>
        [Benchmark]
        [BenchmarkCategory("Deserialize")]
        public UncertainOrderedPairedData? ManualDeserialize() => UncertainOrderedPairedData.FromJson(_json);

        /// <summary>Writes a JSON string using the attributed collection converter and DTOs.</summary>
        /// <returns>The serialized collection.</returns>
        [Benchmark(Baseline = true)]
        [BenchmarkCategory("Serialize")]
        public string ConverterSerialize() => JsonSerializer.Serialize(_data);

        /// <summary>Writes a JSON string directly without DTOs.</summary>
        /// <returns>The serialized collection.</returns>
        [Benchmark]
        [BenchmarkCategory("Serialize")]
        public string ManualSerialize() => _data.ToJson();

        private void Verify(UncertainOrderedPairedData? restored)
        {
            if (restored is null || restored.Count != OrdinateCount || !restored.IsValid
                || !restored.StrictX || !restored.StrictY || restored.OrderX != SortOrder.Ascending
                || restored.OrderY != SortOrder.Ascending || restored.Distribution != UnivariateDistributionType.Normal
                || restored.AllowDifferentDistributionTypes || !double.IsNaN(restored.ValidationTailProbability))
                throw new InvalidOperationException("Deserialized collection settings or validity differ.");

            for (int i = 0; i < OrdinateCount; i++)
            {
                var ordinate = restored[i];
                if (ordinate.X != i || !ordinate.IsValid || ordinate.Y is not Normal normal || normal.Mu != 10d * i || normal.Sigma != 1)
                    throw new InvalidOperationException("Deserialized ordinate values differ.");
            }
        }
    }
}
