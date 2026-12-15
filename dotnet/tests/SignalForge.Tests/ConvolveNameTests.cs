using System.Numerics;
using Xunit;

namespace SignalForge.Tests;

/// <summary>Convolution, upsampling, pulse shaping and the fixed-ratio resamplers name the caller's
/// parameter for a bad argument (ADR 0856).</summary>
public class ConvolveNameTests
{
    private static string? Name(Action f) => Assert.ThrowsAny<ArgumentException>(f).ParamName;

    [Fact]
    public void EmptyConvolveInputsAreNamed()
    {
        Assert.Equal("x", Name(() => Dsp.Convolve(ReadOnlySpan<double>.Empty, [1.0])));
        Assert.Equal("h", Name(() => Dsp.Convolve([1.0], ReadOnlySpan<double>.Empty)));
        Assert.Equal("x", Name(() => Dsp.Convolve(ReadOnlySpan<Complex>.Empty, [1.0])));
        Assert.Equal("h", Name(() => Dsp.Convolve([Complex.One], ReadOnlySpan<double>.Empty)));
        Assert.Equal("x", Name(() => Dsp.Convolve(ReadOnlySpan<Complex>.Empty, [Complex.One])));
        Assert.Equal("h", Name(() => Dsp.Convolve([Complex.One], ReadOnlySpan<Complex>.Empty)));
    }

    [Fact]
    public void UpsampleErrorsAreNamed()
    {
        Assert.Equal("x", Name(() => Dsp.Upsample(ReadOnlySpan<double>.Empty, 2)));
        Assert.Equal("x", Name(() => Dsp.Upsample(ReadOnlySpan<Complex>.Empty, 2)));
        Assert.Equal("factor", Name(() => Dsp.Upsample([1.0], 0)));
        Assert.Equal("factor", Name(() => Dsp.Upsample([Complex.One], 0)));
    }

    [Fact]
    public void PulseShapeErrorsNameItsParameters()
    {
        Assert.Equal("samplesPerSymbol", Name(() => Dsp.PulseShape([1.0], [1.0], 0)));
        Assert.Equal("samplesPerSymbol", Name(() => Dsp.PulseShape([Complex.One], [1.0], 0)));
        Assert.Equal("symbols", Name(() => Dsp.PulseShape(ReadOnlySpan<double>.Empty, [1.0], 2)));
        Assert.Equal("symbols", Name(() => Dsp.PulseShape(ReadOnlySpan<Complex>.Empty, [1.0], 2)));
        Assert.Equal("taps", Name(() => Dsp.PulseShape([1.0], ReadOnlySpan<double>.Empty, 2)));
        Assert.Equal("taps", Name(() => Dsp.PulseShape([Complex.One], ReadOnlySpan<double>.Empty, 2)));
    }

    [Fact]
    public void ResamplerFactorsAreNamed()
    {
        Assert.Equal("factor", Name(() => Dsp.Interpolate([1.0], 0)));
        Assert.Equal("factor", Name(() => Dsp.Interpolate([Complex.One], 0)));
        Assert.Equal("factor", Name(() => Dsp.Decimate([1.0], 0)));
        Assert.Equal("factor", Name(() => Dsp.Decimate([Complex.One], 0)));
        Assert.Equal("up", Name(() => Dsp.Resample([1.0], 0, 1)));
        Assert.Equal("down", Name(() => Dsp.Resample([1.0], 1, 0)));
        Assert.Equal("up", Name(() => Dsp.ResampleTaps(0, 1)));
        Assert.Equal("down", Name(() => Dsp.ResampleTaps(1, 0)));
    }
}
