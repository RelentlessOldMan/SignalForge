using Xunit;

namespace SignalForge.Tests;

/// <summary>Diversities of shares do not depend on the scale of the record, even past the
/// doubles (ADR 0688).</summary>
public class DiversityScaleTests
{
    // twelve dyadic values with four bits each, so every power-of-2 scaling below is exact
    private static readonly double[] X = [.. new[] { 3, 0, 15, 7, 1, 12, 0, 5, 9, 2, 14, 6 }.Select(v => v / 8.0)];

    private static double Call(string name, double[] x) => name switch
    {
        "hill_number_0" => Measurements.HillNumber(x, 0.0),
        "hill_number_0.7" => Measurements.HillNumber(x, 0.7),
        "hill_number_1" => Measurements.HillNumber(x, 1.0),
        "hill_number_3" => Measurements.HillNumber(x, 3.0),
        "hill_evenness" => Measurements.HillEvenness(x, 2.0),
        "renyi_diversity_1" => Measurements.RenyiDiversity(x, 1.0),
        "renyi_diversity_2.5" => Measurements.RenyiDiversity(x, 2.5),
        "renyi_evenness" => Measurements.RenyiEvenness(x, 0.5),
        "tsallis_diversity_1" => Measurements.TsallisDiversity(x, 1.0),
        "tsallis_diversity_2" => Measurements.TsallisDiversity(x, 2.0),
        "tsallis_evenness" => Measurements.TsallisEvenness(x, 3.0),
        "patil_taillie_0" => Measurements.PatilTaillieDiversity(x, 0.0),
        "patil_taillie_-0.5" => Measurements.PatilTaillieDiversity(x, -0.5),
        _ => Measurements.SharmaMittalDiversity(x, 2.0, 0.5),
    };

    public static TheoryData<string, int> Cases()
    {
        var data = new TheoryData<string, int>();
        foreach (string name in new[] { "hill_number_0", "hill_number_0.7", "hill_number_1", "hill_number_3", "hill_evenness", "renyi_diversity_1", "renyi_diversity_2.5", "renyi_evenness", "tsallis_diversity_1", "tsallis_diversity_2", "tsallis_evenness", "patil_taillie_0", "patil_taillie_-0.5", "sharma_mittal" })
        {
            data.Add(name, 1023);
            data.Add(name, -1060);
        }
        return data;
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void TheRecordTimesAPowerOf2GivesTheSameValue(string name, int shift)
    {
        // at 2^1023 the plain total overflows; at 2^-1060 the values are subnormal
        Assert.Equal(Call(name, X), Call(name, [.. X.Select(v => Math.ScaleB(v, shift))]));
    }
}
