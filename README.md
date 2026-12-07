# AutoMaster Assistant (VST3 for FL Studio)

Put it on the Master channel. Play the loudest part of the track, press "Analyze & Fix":
the plugin measures spectrum, LUFS (EBU R128), true-peak, crest and stereo, compares them with a
reference profile (Modern Pop / EDM / Hip-Hop) and tunes the internal chain
Input gain -> AutoEQ (9 bands, +-6 dB, 0.5 dB steps) -> Glue Compressor (1.5-3:1) ->
Stereo (mono-maker < 120 Hz, side up to +20% above 1.5 kHz) -> Limiter (look-ahead 5 ms, -1.0 dBTP, auto makeup to target LUFS).

## Bass guard (no more "bass pumping")
When the bass drops out, a common limiter / compressor releases and everything else (claps, hats, melody) jumps louder.
After Analyze & Fix (Intensity >= 5%) the chain splits the signal at 150 Hz and limits bass and the rest independently
(their ceilings share the final ceiling), the glue compressor ignores the bass in its sidechain (high-pass 150 Hz),
and the final true-peak limiter only acts as a safety stage. Test: without the guard the rest was 9.8 dB louder when the
bass dropped out, with the guard only 0.2-0.4 dB.

## Get the .vst3 without installing anything
1. Upload this folder to a GitHub repository (Source, tests, CMakeLists.txt, build.bat and .github/workflows/build.yml).
2. Actions tab: the build first runs the DSP tests, then builds the plugin (10-15 min).
3. Download the artifact "AutoMasterAssistant-Windows".
4. Copy "AutoMaster Assistant.vst3" to C:\Program Files\Common Files\VST3\
5. FL Studio: Options -> Manage plugins -> Find plugins; put it in an effect slot of the Master channel.

## Local build
Visual Studio 2022 (Desktop C++), CMake, Git; run build.bat as Administrator.

## Tests
tests/ama_tests.cpp (plain C++): LUFS vs EBU values at 44.1/48/96 kHz, gating, true-peak, 1/3-octave spectrum
(pink/white noise), EQ gain at band centres, compressor gain reduction, mono-maker, side boost, limiter ceiling
(checked against an independent x8 FFT true-peak reference), neutral chain = clean passthrough,
Analyze & Fix end-to-end (EQ direction, target LUFS reached, prediction == real chain output), state round trip.

## Notes
- Latency = look-ahead of the limiter (5 ms + 16 samples), reported to the host.
- Profile curves are approximate reference values (see AmaCore.h, "ASSUMPTION"), easy to edit.
- Compare A/B at equal loudness: the fixed chain is louder by design.
