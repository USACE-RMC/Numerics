/*
The suite includes the existing XML path as a fourth implementation: 96 cases.
SerializeXml builds an XElement tree and writes a compact XML string with
SaveOptions.DisableFormatting. DeserializeXml parses that string and reconstructs
the curve through its XElement constructor, including validation. Setup checks
the same fixture values and settings for all four implementations. The XML cases
measure the existing tree-based implementation, not an isolated format comparison.
Results below combine the earlier 72-case JSON run with a separate 24-case XML-only
run on 2026-12-17 using the same machine, runtime, parameters and iteration counts.
JSON was not rerun; small timing differences across runs should not be overinterpreted.

JSON benchmark results, 2026-12-17: 72 cases cover 1/10/100/1000 curves per batch,
10/100/1000 ordinates per curve, and three strategies for reading and writing.
Each invocation processes separate JSON strings sequentially and retains the
batch results. Time and managed allocations below are per batch, not per curve;
allocations are total bytes allocated, not peak live memory. 1 MiB = 1,048,576 bytes.

Largest batch: 1000 curves x 1000 ordinates (one million ordinates).
Operation   | Strategy | Elapsed ms | CPU ms* | Allocated MiB
Deserialize | DTO      |    1042.76 |    1047 |        406.23
Deserialize | Direct   |    1031.63 |    1031 |        406.54
Deserialize | Manual   |     810.42 |     792 |        352.34
Deserialize | XML      |    1016.58 |       - |        639.42
Serialize   | DTO      |     353.06 |     349 |        168.31
Serialize   | Direct   |     368.03 |     375 |        168.27
Serialize   | Manual   |     354.91 |     370 |        259.60
Serialize   | XML      |     766.48 |       - |        833.89

Manual reading saves 22% elapsed time and 13% allocations versus DTO at the largest
batch. Across the requested 10/100/1000-curve batches, read savings are 15-28% in
elapsed time and 13-19% in allocations. Manual writing has no consistent timing
advantage and allocates 54-256% more than DTO. Direct conversion has no consistent
performance advantage over DTO.

XML reading takes about the same time as DTO/direct JSON at the largest batch,
but allocates 57% more than DTO. XML writing takes 2.17x the DTO time and allocates
4.95x as much. This measures the existing XElement tree construction/parsing and
XML conversion code, not an inherent cost of XML independent of implementation.
XML writing creates two elements, four attributes and numeric strings per Normal
ordinate before rendering the final string; JSON writes directly to a buffer.
A streaming XmlWriter comparison would help separate format costs from tree costs.

Scaling at 1000 ordinates per curve:
Curves | DTO read ms | Direct read ms | Manual read ms | XML read ms | XML write ms
    10 |        9.03 |           8.75 |           7.02 |        8.53 |         7.80
   100 |      103.44 |         101.95 |          82.93 |      102.34 |        85.83
  1000 |     1042.76 |        1031.63 |         810.42 |     1016.58 |       766.48
A 100x increase in curve count increases read time 115-118x, write time 94-106x,
and allocations approximately 100x for the JSON strategies. XML read time grows
119x, write time 98x and allocations approximately 100x. Gen2 collections occur
in the largest read batches; the measurements do not isolate their timing cost.

Why DTO and direct allocations are similar:
The DTO copies scalar settings and references the existing ordinate list; it does
not copy the list, ordinates, or distributions. Its wrapper adds only 48 bytes per
curve when writing: about 47 KiB across 1000 curves, or 0.03% of the largest DTO
write allocation. Both paths use JsonSerializer's pooled output buffers, and
share the distribution converter and attributed ordinate serialization.

Why direct reading allocates slightly more than DTO reading:
The direct converter calls reader.GetString() for outer property names. These
strings outweigh the saved DTO wrapper, adding about 328 bytes per curve overall.
Direct writing allocates slightly LESS than DTO writing; the substantially larger
write allocations belong to the fully manual method.

Why manual writing allocates more:
Each ToJson() creates a Utf8JsonWriter over a new MemoryStream. The writer's own
byte buffer and the stream's backing array are allocated in addition to the final
string, with replacement arrays as buffers grow. JsonSerializer instead reuses
pooled output buffers. This per-curve overhead repeats throughout the batch and
is proportionally largest for small curves. The DTO/direct paths reference the
same list; the manual path does not create intermediate per-ordinate JSON strings.
Manual reading matches ordinate property names without allocating strings, while
its input UTF-8 byte array is included in the reported allocations.

BenchmarkDotNet 0.15.8; Release, .NET 10.0.11 x64, SDK 10.0.400, Windows 11;
AMD EPYC 9654, 8 logical cores reported; concurrent workstation GC. One launch,
five warmups and fifteen measurement iterations per case; JSON run: 21m 18s;
XML-only run: 7m 37s. All 24 XML cases completed with setup validation passing.
Fixture: X=i, Y=Normal(10*i+curveIndex,1), strict ascending X/Y, default NaN tail
probability. Setup checks identical JSON and reconstructed values outside timed
work. Results are warm-cache measurements; benchmark runs do not overlap.
* CPU times are approximate, from a separate Process.TotalProcessorTime probe
with at least 0.5s warmup and 2s measurement per case, not BenchmarkDotNet means.
XML CPU time was not separately measured; '-' denotes unavailable CPU measurements.
The Release build succeeds; NuGet reports existing System.Text.Json 10.0.1
vulnerability warnings. Dependency versions were unchanged for this measurement.

Run: dotnet run -c Release --project Benchmarks_Numerics -- --filter
     '*UncertainPairedDataConverterBenchmarks*' --artifacts
     BenchmarkDotNet.Artifacts/uopd-batches-20261217
Local reports: BenchmarkDotNet.Artifacts/uopd-batches-20261217/results/
               Benchmarks_Numerics.Serialization.UncertainPairedDataConverterBenchmarks-report-*
Local charts:  BenchmarkDotNet.Artifacts/uopd-batches-20261217/{scaling,allocations}.png
Local CPU probe and results: BenchmarkDotNet.Artifacts/uopd-batches-20261217/
XML-only run: dotnet run -c Release --no-build --project Benchmarks_Numerics --
              --filter '*UncertainPairedDataConverterBenchmarks.*Xml*' --artifacts
              BenchmarkDotNet.Artifacts/uopd-xml-batches-20261217
Local XML reports: BenchmarkDotNet.Artifacts/uopd-xml-batches-20261217/results/
Artifacts are ignored by Git. These measurements favor DTO writing and manual
reading; they do not establish a performance reason to retain the direct converter.
*/
using System.Text.Json;
using System.Xml.Linq;
using BenchmarkDotNet.Attributes;
using BenchmarkDotNet.Configs;
using BenchmarkDotNet.Exporters;
using Numerics.Data;
using Numerics.Distributions;
using Numerics.Utilities;

namespace Benchmarks_Numerics.Serialization
{
    /// <summary>
    /// Compares three JSON implementations and the existing XML methods for batches of curves.
    /// </summary>
    /// <remarks>Each invocation processes the entire batch as separate strings. XML includes tree construction or parsing. Time and allocations are per batch.</remarks>
    [MemoryDiagnoser]
    [JsonExporterAttribute.Full]
    [SimpleJob(launchCount: 1, warmupCount: 5, iterationCount: 15)]
    [GroupBenchmarksBy(BenchmarkLogicalGroupRule.ByCategory)]
    [CategoriesColumn]
    public class UncertainPairedDataConverterBenchmarks
    {
        private readonly JsonSerializerOptions _dtoOptions = new();
        private readonly JsonSerializerOptions _directOptions = new();
        private UncertainOrderedPairedData[] _data = null!;
        private string[] _json = null!;
        private string[] _xml = null!;

        /// <summary>The number of normally distributed ordinates per curve.</summary>
        [Params(10, 100, 1000)]
        public int Ordinates { get; set; }

        /// <summary>The number of curves processed per invocation.</summary>
        [Params(1, 10, 100, 1000)]
        public int Curves { get; set; }

        /// <summary>
        /// Creates valid curves and verifies identical JSON and equivalent JSON/XML reconstructions outside the timed operations.
        /// </summary>
        [GlobalSetup]
        public void Setup()
        {
            _dtoOptions.Converters.Add(new UncertainOrderedPairedDataConverter());
            _directOptions.Converters.Add(new UncertainOrderedPairedDataDirectConverter());
            _data = new UncertainOrderedPairedData[Curves];
            _json = new string[Curves];
            _xml = new string[Curves];
            for (int curve = 0; curve < Curves; curve++)
            {
                var x = new double[Ordinates];
                var y = new UnivariateDistributionBase[Ordinates];
                for (int i = 0; i < Ordinates; i++)
                {
                    x[i] = i;
                    y[i] = new Normal(i * 10 + curve, 1);
                }
                _data[curve] = new UncertainOrderedPairedData(x, y, true, SortOrder.Ascending,
                    true, SortOrder.Ascending, UnivariateDistributionType.Normal);
                _json[curve] = JsonSerializer.Serialize(_data[curve], _dtoOptions);
                if (_json[curve] != JsonSerializer.Serialize(_data[curve], _directOptions) || _json[curve] != _data[curve].ToJson())
                    throw new InvalidOperationException("The strategies produced different JSON.");
                foreach (var options in new[] { _dtoOptions, _directOptions })
                {
                    ValidateRestored(JsonSerializer.Deserialize<UncertainOrderedPairedData>(_json[curve], options), curve);
                }
                ValidateRestored(UncertainOrderedPairedData.FromJson(_json[curve]), curve);
                _xml[curve] = _data[curve].SaveToXElement().ToString(SaveOptions.DisableFormatting);
                ValidateRestored(new UncertainOrderedPairedData(XElement.Parse(_xml[curve])), curve);
            }
        }

        private void ValidateRestored(UncertainOrderedPairedData? restored, int curve)
        {
            if (restored is null || !restored.IsValid || restored.Count != Ordinates || restored != _data[curve]
                || !restored.StrictX || !restored.StrictY || restored.OrderX != SortOrder.Ascending
                || restored.OrderY != SortOrder.Ascending || restored.Distribution != UnivariateDistributionType.Normal
                || restored.AllowDifferentDistributionTypes || !double.IsNaN(restored.ValidationTailProbability))
                throw new InvalidOperationException("The reconstructed curve does not match the fixture.");
        }

        /// <summary>Serializes each curve through the collection DTO.</summary>
        /// <returns>The batch of JSON strings.</returns>
        [Benchmark(Baseline = true), BenchmarkCategory("Serialize")]
        public string[] SerializeDto()
        {
            var result = new string[Curves];
            for (int i = 0; i < Curves; i++) result[i] = JsonSerializer.Serialize(_data[i], _dtoOptions);
            return result;
        }

        /// <summary>Serializes each curve through direct property writes.</summary>
        /// <returns>The batch of JSON strings.</returns>
        [Benchmark, BenchmarkCategory("Serialize")]
        public string[] SerializeDirect()
        {
            var result = new string[Curves];
            for (int i = 0; i < Curves; i++) result[i] = JsonSerializer.Serialize(_data[i], _directOptions);
            return result;
        }

        /// <summary>Serializes each curve through manual collection and ordinate writers.</summary>
        /// <returns>The batch of JSON strings.</returns>
        [Benchmark, BenchmarkCategory("Serialize")]
        public string[] SerializeManual()
        {
            var result = new string[Curves];
            for (int i = 0; i < Curves; i++) result[i] = _data[i].ToJson();
            return result;
        }

        /// <summary>Builds each curve's XML tree and serializes it without indentation.</summary>
        /// <returns>The batch of XML strings.</returns>
        [Benchmark, BenchmarkCategory("Serialize")]
        public string[] SerializeXml()
        {
            var result = new string[Curves];
            for (int i = 0; i < Curves; i++) result[i] = _data[i].SaveToXElement().ToString(SaveOptions.DisableFormatting);
            return result;
        }

        /// <summary>Deserializes each JSON string through the collection DTO, including validation.</summary>
        /// <returns>The reconstructed batch of curves.</returns>
        [Benchmark(Baseline = true), BenchmarkCategory("Deserialize")]
        public UncertainOrderedPairedData?[] DeserializeDto()
        {
            var result = new UncertainOrderedPairedData?[Curves];
            for (int i = 0; i < Curves; i++) result[i] = JsonSerializer.Deserialize<UncertainOrderedPairedData>(_json[i], _dtoOptions);
            return result;
        }

        /// <summary>Deserializes each JSON string through direct property reads, including validation.</summary>
        /// <returns>The reconstructed batch of curves.</returns>
        [Benchmark, BenchmarkCategory("Deserialize")]
        public UncertainOrderedPairedData?[] DeserializeDirect()
        {
            var result = new UncertainOrderedPairedData?[Curves];
            for (int i = 0; i < Curves; i++) result[i] = JsonSerializer.Deserialize<UncertainOrderedPairedData>(_json[i], _directOptions);
            return result;
        }

        /// <summary>Deserializes each JSON string through manual collection and ordinate readers, including validation.</summary>
        /// <returns>The reconstructed batch of curves.</returns>
        [Benchmark, BenchmarkCategory("Deserialize")]
        public UncertainOrderedPairedData?[] DeserializeManual()
        {
            var result = new UncertainOrderedPairedData?[Curves];
            for (int i = 0; i < Curves; i++) result[i] = UncertainOrderedPairedData.FromJson(_json[i]);
            return result;
        }

        /// <summary>Parses each XML string and reconstructs its curve, including validation.</summary>
        /// <returns>The reconstructed batch of curves.</returns>
        [Benchmark, BenchmarkCategory("Deserialize")]
        public UncertainOrderedPairedData[] DeserializeXml()
        {
            var result = new UncertainOrderedPairedData[Curves];
            for (int i = 0; i < Curves; i++) result[i] = new UncertainOrderedPairedData(XElement.Parse(_xml[i]));
            return result;
        }
    }
}
