/*
Benchmark results, 2026-12-03: fully manual deserialization used 25-27% less time
and allocated 13-19% fewer bytes than the DTO path. Manual serialization had only
small timing gains at 100 and 1000 ordinates, with substantially more allocations.
Direct collection conversion did not consistently improve on the DTO. All three
strategies retain the existing distribution converter, list ownership, and validation.
DTO/direct use attributed ordinate serialization; manual reads/writes ordinates
directly and matches property names without allocating strings.

Mean time is elapsed microseconds per call; memory is managed bytes allocated per
call, not peak live memory. All columns are from the same 18-case benchmark run.

Operation   | Ordinates | DTO us  | Direct us | Manual us | DTO bytes | Direct bytes | Manual bytes
Deserialize |        10 |   9.797 |    10.119 |     7.190 |     5,184 |        5,512 |        4,184
Deserialize |       100 |  86.821 |    89.167 |    64.822 |    44,472 |       44,800 |       38,256
Deserialize |      1000 | 872.133 |   870.026 |   654.382 |   425,952 |      426,280 |      369,336
Serialize   |        10 |   3.749 |     4.151 |     3.827 |     2,384 |        2,336 |        8,544
Serialize   |       100 |  34.646 |    34.188 |    33.613 |    17,864 |       17,816 |       34,832
Serialize   |      1000 | 392.166 |   393.864 |   377.407 |   176,295 |      176,247 |      272,023

Manual read savings versus DTO: 2.608/22.000/217.751 us (26.6/25.3/25.0%) and
1,000/6,216/56,616 bytes (19.3/14.0/13.3%) at 10/100/1000 ordinates. Manual write
time changes are +2.1/-3.0/-3.8%, with allocation increases of 258.4/95.0/54.3%.
The manual writer uses Utf8JsonWriter over MemoryStream, retaining writer/stream
buffers in addition to the returned string. The input UTF-8 byte array is included
in manual read allocations. There are no intermediate per-ordinate JSON strings.

Direct conversion saves 48 bytes on writing and adds 328 bytes on reading, where
it allocates outer property-name strings. At 1000 ordinates DTO/direct timing
confidence intervals overlap for both operations; manual/DTO write intervals also
overlap at 10. From 100 to 1000 ordinates, read time grows 9.8-10.1x and allocations
9.5-9.7x across strategies, consistent with linear scaling. Write time grows
11.2-11.5x, with Gen2 collections at 1000 ordinates for all three strategies.

BenchmarkDotNet 0.15.8; Release, .NET 10.0.9 x64, Windows 11; concurrent workstation
GC; one launch, five warmups, fifteen measurement iterations per case. CPU model
was not detected and the power plan could not be changed. These are warm-cache
microbenchmarks, not CPU-counter measurements. Fixture: X=i, Y=Normal(10*i,1),
strict ascending X/Y, default NaN tail probability. Valid curves require a full
validation pass. Each operation uses a JSON string; setup verifies identical JSON
and reconstruction outside the timed work. No benchmark runs overlap.

Run: dotnet run -c Release --project Benchmarks_Numerics -- --filter
     '*UncertainPairedDataConverterBenchmarks*' --artifacts
     BenchmarkDotNet.Artifacts/uopd-three-strategies
Raw reports: BenchmarkDotNet.Artifacts/uopd-three-strategies/results/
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
    /// Compares the collection DTO, direct converter, and fully manual JSON methods.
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
            if (_json != JsonSerializer.Serialize(_data, _directOptions) || _json != _data.ToJson())
                throw new InvalidOperationException("The strategies produced different JSON.");
            foreach (var options in new[] { _dtoOptions, _directOptions })
            {
                ValidateRestored(JsonSerializer.Deserialize<UncertainOrderedPairedData>(_json, options));
            }
            ValidateRestored(UncertainOrderedPairedData.FromJson(_json));
        }

        private void ValidateRestored(UncertainOrderedPairedData? restored)
        {
            if (restored is null || !restored.IsValid || restored.Count != Ordinates || restored != _data
                || !restored.StrictX || !restored.StrictY || restored.OrderX != SortOrder.Ascending
                || restored.OrderY != SortOrder.Ascending || restored.Distribution != UnivariateDistributionType.Normal
                || restored.AllowDifferentDistributionTypes || !double.IsNaN(restored.ValidationTailProbability))
                throw new InvalidOperationException("The reconstructed curve does not match the fixture.");
        }

        /// <summary>Serializes to a JSON string through the collection DTO.</summary>
        /// <returns>The JSON string.</returns>
        [Benchmark(Baseline = true), BenchmarkCategory("Serialize")]
        public string SerializeDto() => JsonSerializer.Serialize(_data, _dtoOptions);

        /// <summary>Serializes to a JSON string through direct property writes.</summary>
        /// <returns>The JSON string.</returns>
        [Benchmark, BenchmarkCategory("Serialize")]
        public string SerializeDirect() => JsonSerializer.Serialize(_data, _directOptions);

        /// <summary>Serializes through manual collection and ordinate writers.</summary>
        /// <returns>The JSON string.</returns>
        [Benchmark, BenchmarkCategory("Serialize")]
        public string SerializeManual() => _data.ToJson();

        /// <summary>Deserializes a JSON string through the collection DTO, including validation.</summary>
        /// <returns>The reconstructed curve.</returns>
        [Benchmark(Baseline = true), BenchmarkCategory("Deserialize")]
        public UncertainOrderedPairedData? DeserializeDto() => JsonSerializer.Deserialize<UncertainOrderedPairedData>(_json, _dtoOptions);

        /// <summary>Deserializes a JSON string through direct property reads, including validation.</summary>
        /// <returns>The reconstructed curve.</returns>
        [Benchmark, BenchmarkCategory("Deserialize")]
        public UncertainOrderedPairedData? DeserializeDirect() => JsonSerializer.Deserialize<UncertainOrderedPairedData>(_json, _directOptions);

        /// <summary>Deserializes through manual collection and ordinate readers, including validation.</summary>
        /// <returns>The reconstructed curve.</returns>
        [Benchmark, BenchmarkCategory("Deserialize")]
        public UncertainOrderedPairedData? DeserializeManual() => UncertainOrderedPairedData.FromJson(_json);
    }
}
