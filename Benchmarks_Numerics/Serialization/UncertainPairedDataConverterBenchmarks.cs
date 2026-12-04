/*
Benchmark results, 2026-12-03: replacing the collection DTO with direct property
handling produced no consistent timing improvement. Direct writing saved 48 bytes
per call. Direct reading allocated 328 extra bytes and took 1-3% longer in this run.
Both strategies use the same attributed ordinates, distribution converter, list
ownership, and validation. The direct reader allocates outer property-name strings.

Mean time is elapsed microseconds per call; memory is managed bytes allocated per
call, not peak live memory. Delta is direct minus DTO; negative time favors direct.

Operation   | Ordinates | DTO us  | Direct us | Delta us | DTO bytes | Direct bytes
Deserialize |        10 |   9.708 |    10.002 |   +0.295 |     5,184 |        5,512
Deserialize |       100 |  85.725 |    86.876 |   +1.152 |    44,472 |       44,800
Deserialize |      1000 | 839.702 |   859.102 |  +19.400 |   425,952 |      426,280
Serialize   |        10 |   3.735 |     4.129 |   +0.394 |     2,384 |        2,336
Serialize   |       100 |  35.338 |    34.910 |   -0.427 |    17,864 |       17,816
Serialize   |      1000 | 451.179 |   423.418 |  -27.761 |   176,295 |      176,247

Direct read time changes: +3.0%, +1.3%, +2.3%. Direct write changes: +10.5%, -1.2%,
-6.2%. The 100-ordinate write confidence intervals overlap. From 100 to 1000
ordinates, read time grows 9.8-9.9x and allocations 9.5-9.6x. Write time grows
12.1-12.8x; Gen2 collections appear at 1000 ordinates. The allocation difference
between strategies is constant, so its relative importance decreases with size.

BenchmarkDotNet 0.15.8; Release, .NET 10.0.9 x64, Windows 11; concurrent workstation
GC; one launch, five warmups, fifteen measurement iterations per case. CPU model
was not detected and the power plan could not be changed. These are warm-cache
microbenchmarks, not CPU-counter measurements. Fixture: X=i, Y=Normal(10*i,1),
strict ascending X/Y, default NaN tail probability. Valid curves require a full
validation pass. Each operation uses a JSON string; setup verifies identical JSON
and reconstruction outside the timed work. No benchmark runs overlap.

Run: dotnet run -c Release --project Benchmarks_Numerics -- --filter
     '*UncertainPairedDataConverterBenchmarks*' --artifacts
     BenchmarkDotNet.Artifacts/uopd-dto-vs-direct
Raw reports: BenchmarkDotNet.Artifacts/uopd-dto-vs-direct/results/
             Benchmarks_Numerics.Serialization.UncertainPairedDataConverterBenchmarks-report-*
*/
using System.Text.Json;
using BenchmarkDotNet.Attributes;
using BenchmarkDotNet.Configs;
using BenchmarkDotNet.Exporters;
using Numerics.Data;
using Numerics.Distributions;
using Numerics.Utilities;

namespace Benchmarks_Numerics.Serialization
{
    /// <summary>
    /// Compares the collection DTO with direct property conversion using the same ordinate and distribution contracts.
    /// </summary>
    [MemoryDiagnoser]
    [JsonExporterAttribute.Full]
    [SimpleJob(launchCount: 1, warmupCount: 5, iterationCount: 15)]
    [GroupBenchmarksBy(BenchmarkLogicalGroupRule.ByCategory)]
    [CategoriesColumn]
    public class UncertainPairedDataConverterBenchmarks
    {
        private readonly JsonSerializerOptions _dtoOptions = new();
        private readonly JsonSerializerOptions _directOptions = new();
        private UncertainOrderedPairedData _data = null!;
        private string _json = string.Empty;

        /// <summary>The number of normally distributed ordinates.</summary>
        [Params(10, 100, 1000)]
        public int Ordinates { get; set; }

        /// <summary>
        /// Creates valid curves and verifies identical JSON and reconstructed values outside the timed operations.
        /// </summary>
        [GlobalSetup]
        public void Setup()
        {
            _dtoOptions.Converters.Add(new UncertainOrderedPairedDataConverter());
            _directOptions.Converters.Add(new UncertainOrderedPairedDataDirectConverter());
            var x = new double[Ordinates];
            var y = new UnivariateDistributionBase[Ordinates];
            for (int i = 0; i < Ordinates; i++)
            {
                x[i] = i;
                y[i] = new Normal(i * 10, 1);
            }
            _data = new UncertainOrderedPairedData(x, y, true, SortOrder.Ascending,
                true, SortOrder.Ascending, UnivariateDistributionType.Normal);
            _json = JsonSerializer.Serialize(_data, _dtoOptions);
            if (_json != JsonSerializer.Serialize(_data, _directOptions))
                throw new InvalidOperationException("The converters produced different JSON.");
            foreach (var options in new[] { _dtoOptions, _directOptions })
            {
                var restored = JsonSerializer.Deserialize<UncertainOrderedPairedData>(_json, options);
                if (restored is null || !restored.IsValid || restored.Count != Ordinates || restored != _data
                    || !restored.StrictX || !restored.StrictY || restored.OrderX != SortOrder.Ascending
                    || restored.OrderY != SortOrder.Ascending || restored.Distribution != UnivariateDistributionType.Normal
                    || restored.AllowDifferentDistributionTypes || !double.IsNaN(restored.ValidationTailProbability))
                    throw new InvalidOperationException("The reconstructed curve does not match the fixture.");
            }
        }

        /// <summary>Serializes to a JSON string through the collection DTO.</summary>
        /// <returns>The JSON string.</returns>
        [Benchmark(Baseline = true), BenchmarkCategory("Serialize")]
        public string SerializeDto() => JsonSerializer.Serialize(_data, _dtoOptions);

        /// <summary>Serializes to a JSON string through direct property writes.</summary>
        /// <returns>The JSON string.</returns>
        [Benchmark, BenchmarkCategory("Serialize")]
        public string SerializeDirect() => JsonSerializer.Serialize(_data, _directOptions);

        /// <summary>Deserializes a JSON string through the collection DTO, including validation.</summary>
        /// <returns>The reconstructed curve.</returns>
        [Benchmark(Baseline = true), BenchmarkCategory("Deserialize")]
        public UncertainOrderedPairedData? DeserializeDto() => JsonSerializer.Deserialize<UncertainOrderedPairedData>(_json, _dtoOptions);

        /// <summary>Deserializes a JSON string through direct property reads, including validation.</summary>
        /// <returns>The reconstructed curve.</returns>
        [Benchmark, BenchmarkCategory("Deserialize")]
        public UncertainOrderedPairedData? DeserializeDirect() => JsonSerializer.Deserialize<UncertainOrderedPairedData>(_json, _directOptions);
    }
}
