#include "../Source/AmaCore.h"
#include <functional>
#include <cstdio>

static int failures = 0;
#define CHECK(cond, ...) do { if (!(cond)) { std::printf ("FAIL: "); std::printf (__VA_ARGS__); std::printf ("\n"); ++failures; } else { std::printf ("ok:   "); std::printf (__VA_ARGS__); std::printf ("\n"); } } while (0)

static const double PI = ama::kPi;

// детерминированный шум (одинаков на любой платформе)
struct Rng { uint64_t s = 88172645463325252ULL; float next() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return (float) ((double) (s >> 11) / 9007199254740992.0) * 2.0f - 1.0f; } };

static std::vector<float> sine (double f, double amp, double secs, double sr, double phase = 0.0)
{
    std::vector<float> x ((size_t) (secs * sr));
    for (size_t i = 0; i < x.size(); ++i) x[i] = (float) (amp * std::sin (2 * PI * f * (double) i / sr + phase));
    return x;
}
static double rmsOf (const std::vector<float>& x, size_t a, size_t b)
{ double s = 0; for (size_t i = a; i < b; ++i) s += (double) x[i] * x[i]; return std::sqrt (s / (double) (b - a)); }

// шум с заданной огибающей (T(f) = уровень 1/3-окт. полосы в дБ): FFT-формирование
template <class F> static std::vector<float> shapedNoise (F level, double sr, uint64_t seed, int log2n = 20)
{
    const size_t N = (size_t) 1 << log2n; Rng rng; rng.s ^= seed * 0x9E3779B97F4A7C15ULL;
    std::vector<std::complex<float>> X (N);
    for (size_t i = 0; i < N; ++i) X[i] = { rng.next(), 0.f };
    ama::fft (X);
    for (size_t k = 0; k <= N / 2; ++k)
    {
        const double f = (double) k * sr / (double) N;
        const double amp = f < 15.0 ? 0.0 : std::sqrt (std::pow (10.0, level (f) / 10.0) / f);
        X[k] *= (float) amp; if (k > 0 && k < N / 2) X[N - k] *= (float) amp;
    }
    for (auto& v : X) v = std::conj (v);
    ama::fft (X);
    std::vector<float> out (N); double e = 0;
    for (size_t i = 0; i < N; ++i) { out[i] = X[i].real(); e += (double) out[i] * out[i]; }
    const float g = (float) (0.1 / std::sqrt (e / (double) N));           // RMS = -20 dBFS
    for (auto& v : out) v *= g;
    return out;
}

static double slopeDbPerOct (const ama::Analysis& a, double f1, double f2)
{
    double sx = 0, sy = 0, sxx = 0, sxy = 0; int n = 0;
    for (int b = 0; b < ama::kNumBands; ++b)
    {
        const double fc = ama::bandCenter (b); if (! a.bandOk[b] || fc < f1 || fc > f2) continue;
        const double x = std::log2 (fc), y = a.band[b]; sx += x; sy += y; sxx += x * x; sxy += x * y; ++n;
    }
    return (n * sxy - sx * sy) / (n * sxx - sx * sx);
}


// независимый эталон true-peak: точная передискретизация x8 через FFT (дополнение нулями спектра)
static double exactTruePeakDb (const std::vector<float>& x)
{
    size_t N = 1; while (N < x.size()) N <<= 1; const size_t M = N * 8;
    std::vector<std::complex<float>> X (N); for (size_t i = 0; i < x.size(); ++i) X[i] = { x[i], 0.f };
    ama::fft (X);
    std::vector<std::complex<float>> Y (M);
    for (size_t k = 0; k < N / 2; ++k) { Y[k] = X[k]; Y[M - 1 - k] = X[N - 1 - k]; }
    for (auto& v : Y) v = std::conj (v);
    ama::fft (Y);
    double pk = 0; for (auto& v : Y) pk = std::max (pk, (double) std::abs (v.real()) / (double) N);
    return ama::linToDb (pk);
}

static double measureGainDb (const std::function<void (float*, float*, int)>& proc, double f, double sr)
{
    auto x = sine (f, 0.1, 1.5, sr); std::vector<float> y = x;
    proc (y.data(), y.data(), (int) y.size());     // l и r указывают в один буфер: тест моно-линейных блоков
    return ama::linToDb (rmsOf (y, (size_t) (0.6 * sr), y.size()) / rmsOf (x, (size_t) (0.6 * sr), x.size()));
}

int main()
{
    // ---------------- LUFS (EBU R128)
    for (double sr : { 44100.0, 48000.0, 96000.0 })
    {
        auto s = sine (1000.0, std::pow (10.0, -20.0 / 20.0), 20.0, sr);
        double lufs = ama::integratedLufs (s.data(), s.data(), (int) s.size(), sr);
        CHECK (std::abs (lufs + 20.0) < 0.15, "LUFS: stereo 1 kHz sine at -20 dBFS = %.2f LUFS @ %.0f Hz (expected -20.0)", lufs, sr);
    }
    {   // 100 Гц тише по K-weighting? Мини-проверка АЧХ: 100 Гц около -0.3 дБ относительно 1 кГц, 10 кГц около +3 дБ
        const double sr = 48000.0;
        auto a = sine (1000, 0.1, 10, sr), b = sine (10000, 0.1, 10, sr), c = sine (100, 0.1, 10, sr);
        double la = ama::integratedLufs (a.data(), a.data(), (int) a.size(), sr), lb = ama::integratedLufs (b.data(), b.data(), (int) b.size(), sr), lc = ama::integratedLufs (c.data(), c.data(), (int) c.size(), sr);
        CHECK (lb - la > 2.0 && lb - la < 4.0, "K-weighting: 10 kHz is %+.2f dB vs 1 kHz (expected about +3..+4)", lb - la);
        CHECK (lc - la < -0.5 && lc - la > -3.0, "K-weighting: 100 Hz is %+.2f dB vs 1 kHz (expected about -1..-2)", lc - la);
    }
    {   // гейтинг: тишина и очень тихий кусок не должны влиять
        const double sr = 48000.0; auto loud = sine (1000, std::pow (10.0, -14.0 / 20.0), 10, sr), quiet = sine (1000, std::pow (10.0, -45.0 / 20.0), 10, sr);
        std::vector<float> x = loud; x.insert (x.end(), quiet.begin(), quiet.end()); x.insert (x.end(), (size_t) (10 * sr), 0.0f);
        double l = ama::integratedLufs (x.data(), x.data(), (int) x.size(), sr);
        CHECK (std::abs (l + 14.0) < 0.3, "LUFS gating: loud+quiet+silence = %.2f (expected -14.0)", l);
        std::vector<float> z ((size_t) (10 * sr), 0.0f);
        CHECK (ama::integratedLufs (z.data(), z.data(), (int) z.size(), sr) < -100.0, "LUFS: silence reads -inf");
    }

    // ---------------- true-peak
    {
        const double sr = 44100.0; auto s = sine (sr / 4.0, 1.0, 2.0, sr, PI / 4.0);
        double sp = 0; for (float v : s) sp = std::max (sp, (double) std::abs (v));
        double tp = ama::truePeakDb (s.data(), s.data(), (int) s.size());
        CHECK (std::abs (ama::linToDb (sp) + 3.01) < 0.05, "true-peak setup: sample peak %.2f dB (expected -3.01)", ama::linToDb (sp));
        CHECK (tp > -0.2 && tp < 0.1, "true-peak: %.2f dBTP (expected about 0, sample peak is -3.01)", tp);
    }

    // ---------------- спектр и анализ
    {
        const double sr = 48000.0;
        auto pink = shapedNoise ([] (double) { return 0.0; }, sr, 1);                       // плоские полосы 1/3 окт. = розовый шум
        auto white = shapedNoise ([] (double f) { return 10.0 * std::log10 (f); }, sr, 2);  // белый: полоса растёт как f
        std::vector<float> p ((size_t) (20 * sr)), w ((size_t) (20 * sr));
        for (size_t i = 0; i < p.size(); ++i) { p[i] = pink[i]; w[i] = white[i]; }
        auto ap = ama::analyse (p.data(), p.data(), (int) p.size(), sr), aw = ama::analyse (w.data(), w.data(), (int) w.size(), sr);
        double sp = slopeDbPerOct (ap, 100, 10000), sw = slopeDbPerOct (aw, 100, 10000);
        CHECK (std::abs (sp) < 0.4, "spectrum: pink noise slope %.2f dB/oct (expected 0)", sp);
        CHECK (std::abs (sw - 3.0) < 0.4, "spectrum: white noise slope %.2f dB/oct (expected +3)", sw);
        CHECK (ap.valid && std::abs (ap.correlation - 1.0) < 1e-6 && ap.width < 1e-6, "stereo metrics: identical channels -> corr 1, width 0");
        CHECK (ap.lufs > -19.0 && ap.lufs < -14.0, "analysis: pink noise at -20 dBFS RMS reads %.1f LUFS (sane range -19..-14)", ap.lufs);
        // стерео-метрики на противофазе и на независимых каналах
        std::vector<float> ni (p.size()), nj (p.size()); Rng r1, r2; r2.s ^= 12345;
        for (size_t i = 0; i < p.size(); ++i) { ni[i] = 0.1f * r1.next(); nj[i] = 0.1f * r2.next(); }
        auto au = ama::analyse (ni.data(), nj.data(), (int) ni.size(), sr);
        CHECK (std::abs (au.correlation) < 0.05 && std::abs (au.width - 0.5) < 0.03, "stereo metrics: independent noise corr %.3f width %.3f (expected 0 / 0.5)", au.correlation, au.width);
        std::vector<float> inv = p; for (auto& v : inv) v = -v;
        auto ai = ama::analyse (p.data(), inv.data(), (int) p.size(), sr);
        CHECK (ai.correlation < -0.999, "stereo metrics: out of phase corr %.3f", ai.correlation);
    }
    {   auto s = sine (440, 0.5, 1.0, 48000.0); auto a = ama::analyse (s.data(), s.data(), (int) s.size(), 48000.0);
        CHECK (! a.valid, "analysis: audio shorter than 3 s is rejected ('%s')", a.reason.c_str());
        std::vector<float> z ((size_t) (48000 * 5), 0.0f); a = ama::analyse (z.data(), z.data(), (int) z.size(), 48000.0);
        CHECK (! a.valid, "analysis: silence is rejected ('%s')", a.reason.c_str()); }

    // ---------------- эквалайзер: усиление в центре полосы совпадает с заданным
    for (double sr : { 44100.0, 48000.0 })
        for (int j = 0; j < ama::kNumEq; ++j)
        {
            const ama::EqBandDef d = ama::eqBands()[j]; float g[ama::kNumEq] {};
            const float want = (j % 2 == 0) ? 4.0f : -5.0f; g[j] = want;
            ama::ParamEq eq; eq.prepare (sr); eq.setGains (g);
            const double f = d.type == ama::BandType::Peak ? d.freq : (d.type == ama::BandType::LowShelf ? d.freq / 5.0 : std::min (d.freq * 1.9, sr * 0.42));
            const double got = measureGainDb ([&] (float* l, float*, int n) { std::vector<float> r (l, l + n); eq.process (l, r.data(), n); }, f, sr);
            const double tol = d.type == ama::BandType::Peak ? 0.2 : 0.8;
            CHECK (std::abs (got - want) < tol, "EQ band %d (%.0f Hz) @%.0f Hz: %.2f dB (expected %.1f) sr %.0f", j, d.freq, f, got, want, sr);
        }

    // ---------------- компрессор
    {
        const double sr = 48000.0; ama::Compressor c; c.prepare (sr); c.set (true, -18.0f, 2.0f, 30.0f, 150.0f, 6.0f);
        auto x = sine (440, 0.5, 4.0, sr); std::vector<float> y = x, y2 = x; c.process (y.data(), y2.data(), (int) y.size());
        double grDb = -ama::linToDb (rmsOf (y, (size_t) (3 * sr), y.size()) / rmsOf (x, (size_t) (3 * sr), x.size()));
        CHECK (std::abs (grDb - 6.0) < 0.8, "compressor: -6 dBFS sine, thr -18, ratio 2 -> GR %.2f dB (expected 6.0)", grDb);
        ama::Compressor q; q.prepare (sr); q.set (true, -18.0f, 2.0f, 30.0f, 150.0f, 6.0f);
        auto lo = sine (440, 0.05, 2.0, sr); auto lo2 = lo; q.process (lo.data(), lo2.data(), (int) lo.size());
        auto ref = sine (440, 0.05, 2.0, sr);
        double d = 0; for (size_t i = 0; i < lo.size(); ++i) d = std::max (d, (double) std::abs (lo[i] - ref[i]));
        CHECK (d < 2e-3, "compressor: signal below threshold is untouched (max diff %.5f)", d);
    }

    // ---------------- стерео
    {
        const double sr = 48000.0; ama::StereoProc sp; sp.prepare (sr); sp.set (true, 120.0f, 1.2f);
        auto a = sine (60, 0.3, 2.0, sr); std::vector<float> l = a, r = a; for (auto& v : r) v = -v;      // 60 Гц в противофазе
        sp.process (l.data(), r.data(), (int) l.size());
        const double resid = rmsOf (l, (size_t) sr, l.size()) / rmsOf (a, (size_t) sr, a.size());
        CHECK (resid < 0.12, "mono-maker: 60 Hz out-of-phase residual %.3f of original (expected < 0.12)", resid);

        ama::StereoProc sp2; sp2.prepare (sr); sp2.set (true, 120.0f, 1.2f);
        auto m = sine (1000, 0.3, 2.0, sr); std::vector<float> ml = m, mr = m; sp2.process (ml.data(), mr.data(), (int) ml.size());
        const double dm = std::abs (ama::linToDb (rmsOf (ml, (size_t) sr, ml.size()) / rmsOf (m, (size_t) sr, m.size())));
        double dlr = 0; for (size_t i = 0; i < m.size(); ++i) dlr = std::max (dlr, (double) std::abs (ml[i] - mr[i]));
        CHECK (dm < 0.05 && dlr < 1e-6, "stereo: mono 1 kHz stays mono and keeps its level (%.3f dB change)", dm);

        ama::StereoProc sp3; sp3.prepare (sr); sp3.set (true, 120.0f, 1.2f);
        auto h = sine (5000, 0.2, 2.0, sr); std::vector<float> hl = h, hr = h; for (auto& v : hr) v = -v;   // чистый side на 5 кГц
        sp3.process (hl.data(), hr.data(), (int) hl.size());
        const double gain = ama::linToDb (rmsOf (hl, (size_t) sr, hl.size()) / rmsOf (h, (size_t) sr, h.size()));
        CHECK (std::abs (gain - ama::linToDb (1.2)) < 0.3, "stereo: 5 kHz side boosted %.2f dB (expected %.2f)", gain, ama::linToDb (1.2));

        ama::StereoProc off; off.prepare (sr); off.set (false, 120.0f, 1.0f);
        auto t = sine (300, 0.3, 1.0, sr); std::vector<float> tl = t, tr = t; for (size_t i = 0; i < tr.size(); ++i) tr[i] *= 0.5f;
        auto tl0 = tl, tr0 = tr; off.process (tl.data(), tr.data(), (int) tl.size());
        CHECK (tl == tl0 && tr == tr0, "stereo: disabled = bit-exact passthrough");
    }

    // ---------------- лимитер
    for (double sr : { 44100.0, 48000.0, 96000.0 })
    {
        ama::Limiter lim; lim.prepare (sr); lim.set (-1.0, 80.0);
        const int n = (int) (6 * sr); const int D = lim.latency();
        std::vector<float> l ((size_t) (n + D), 0.0f), r ((size_t) (n + D), 0.0f); Rng rng;
        for (int i = 0; i < n; ++i)    // громкий материал: синус +6 dBFS с разрывами, плюс шум и межсэмпловые пики на fs/4
        {
            const double t = (double) i / sr;
            double v = 2.0 * std::sin (2 * PI * 55.0 * t) + 0.4 * rng.next();
            if (((int) (t * 4)) % 2 == 0) v += 1.5 * std::sin (2 * PI * (sr / 4.0) * t + PI / 4.0);
            l[(size_t) i] = (float) v; r[(size_t) i] = (float) (0.8 * v);
        }
        lim.process (l.data(), r.data(), n + D);
        double sp = 0; for (int i = D; i < n + D; ++i) sp = std::max (sp, std::max (std::abs ((double) l[(size_t) i]), std::abs ((double) r[(size_t) i])));
        const double tp = ama::truePeakDb (l.data() + D, r.data() + D, n);
        CHECK (ama::linToDb (sp) <= -1.0 + 1e-3, "limiter @%.0f Hz: sample peak %.3f dBFS <= -1.0", sr, ama::linToDb (sp));
        CHECK (tp <= -1.0 + 0.1, "limiter @%.0f Hz: true-peak %.3f dBTP <= -0.9 (ceiling -1.0)", sr, tp);
    }

    {   // потолок -1.0 dBTP проверяем НЕЗАВИСИМЫМ эталоном (точная передискретизация x8), а не нашим же измерителем
        const double sr = 48000.0; ama::Limiter lim; lim.prepare (sr); lim.set (-1.0, 80.0);
        const int n = (int) (6 * sr), D = lim.latency(); std::vector<float> l ((size_t) (n + D), 0.0f), r ((size_t) (n + D), 0.0f); Rng rng;
        for (int i = 0; i < n; ++i)
        {
            const double t = (double) i / sr; double v = 2.0 * std::sin (2 * PI * 55.0 * t) + 0.4 * rng.next();
            if (((int) (t * 4)) % 2 == 0) v += 1.5 * std::sin (2 * PI * (sr / 4.0) * t + PI / 4.0);
            l[(size_t) i] = (float) v; r[(size_t) i] = (float) (0.8 * v);
        }
        lim.process (l.data(), r.data(), n + D);
        std::vector<float> ol (l.begin() + D, l.end()), orr (r.begin() + D, r.end());
        const double ref = std::max (exactTruePeakDb (ol), exactTruePeakDb (orr));
        CHECK (ref <= -1.0 + 0.02, "limiter: EXACT true-peak (x8 FFT reference) %.3f dBTP <= -1.0 on the hardest test signal", ref);
        // музыкоподобный сигнал: низ + шум + удары
        std::vector<float> m ((size_t) (n + D), 0.0f), m2; Rng r2; r2.s ^= 99;
        for (int i = 0; i < n; ++i) { const double t = (double) i / sr; const double beat = std::exp (-std::fmod (t, 0.5) * 18.0); m[(size_t) i] = (float) (1.6 * beat * std::sin (2 * PI * 50 * t) + 0.5 * r2.next() * beat + 0.3 * std::sin (2 * PI * 3000 * t)); }
        m2 = m; ama::Limiter lim2; lim2.prepare (sr); lim2.set (-1.0, 80.0); lim2.process (m.data(), m2.data(), n + D);
        std::vector<float> om (m.begin() + D, m.end());
        CHECK (exactTruePeakDb (om) <= -1.0 + 0.02, "limiter: EXACT true-peak on drum-like signal %.3f dBTP <= -1.0", exactTruePeakDb (om));
    }
    {
        const double sr = 48000.0; ama::Limiter lim; lim.prepare (sr); lim.set (-1.0, 80.0);
        auto x = sine (440, 0.1, 2.0, sr); const int D = lim.latency(); std::vector<float> y = x; y.resize (x.size() + (size_t) D, 0.0f); std::vector<float> y2 = y;
        lim.process (y.data(), y2.data(), (int) y.size());
        double d = 0; for (size_t i = 0; i < x.size(); ++i) d = std::max (d, (double) std::abs (y[i + (size_t) D] - x[i]));
        CHECK (d < 1e-5, "limiter: quiet signal passes unchanged apart from %d samples latency (max diff %.2e)", D, d);
        CHECK (D == (int) std::lround (0.005 * sr) + 16, "limiter: 5 ms look-ahead + 16 samples detector delay (latency %d samples)", D);
    }

    // ---------------- цепочка: нейтральные параметры = задержанный вход
    {
        const double sr = 48000.0; ama::Chain c; c.prepare (sr); c.setParams (ama::ChainParams{});
        auto x = sine (777, 0.4, 2.0, sr); std::vector<float> l = x, r = x; for (auto& v : r) v *= 0.7f;
        auto l0 = l, r0 = r; const int D = c.latency(); l.resize (l.size() + (size_t) D, 0.0f); r.resize (r.size() + (size_t) D, 0.0f);
        c.process (l.data(), r.data(), (int) l.size());
        double d = 0; for (size_t i = 0; i < l0.size(); ++i) d = std::max (d, std::max ((double) std::abs (l[i + (size_t) D] - l0[i]), (double) std::abs (r[i + (size_t) D] - r0[i])));
        CHECK (d < 1e-5, "chain: neutral parameters = clean passthrough (max diff %.2e)", d);
    }
    {   ama::ChainParams p; p.inputGainDb = -3.5f; p.eqGainDb[2] = 2.5f; p.compOn = true; p.compRatio = 2.3f; p.monoMakerOn = true; p.sideGain = 1.15f; p.makeupDb = 4.5f;
        ama::ChainParams q; bool ok = ama::ChainParams::deserialize (p.serialize(), q);
        CHECK (ok && std::abs (q.inputGainDb + 3.5f) < 1e-3 && std::abs (q.eqGainDb[2] - 2.5f) < 1e-3 && q.compOn && std::abs (q.compRatio - 2.3f) < 1e-3 && q.monoMakerOn && std::abs (q.sideGain - 1.15f) < 1e-3 && std::abs (q.makeupDb - 4.5f) < 1e-3, "state: ChainParams serialize/deserialize round trip");
        CHECK (! ama::ChainParams::deserialize ("1 2 3", q), "state: corrupted data is rejected"); }


    // ---------------- Bass guard: бас больше не "качает" остальной звук
    {
        const double sr = 48000.0; const int secs = 8; const size_t N = (size_t) (secs * sr);
        Rng rng; std::vector<float> l (N), r (N);
        ama::Biquad hp1, hp2; const auto hpc = ama::makeHighpass (sr, 600.0, 0.70710678); hp1.c = hpc; hp2.c = hpc;
        for (size_t i = 0; i < N; ++i)
        {
            const double t = (double) i / sr;
            const bool bassOn = ((int) t) % 2 == 0;                                     // бас играет секунду, секунду молчит
            const double bass = bassOn ? 0.5 * std::sin (2 * PI * 55.0 * t) : 0.0;
            const double hi = hp2.process (hp1.process (0.12 * rng.next()));            // "клэпы / хэты / мелодия": шум выше 600 Гц, всегда одинаковый
            l[i] = (float) (bass + hi); r[i] = (float) (bass + 0.9 * hi);
        }
        // уровень верха (выше 800 Гц) на выходе в секундах [a,b) с учётом задержки цепочки
        auto highLevelDb = [&] (const std::vector<float>& out, int D, double a, double b)
        {
            ama::Biquad h1, h2; const auto c = ama::makeHighpass (sr, 800.0, 0.70710678); h1.c = c; h2.c = c; double e = 0; size_t cnt = 0;
            for (size_t i = 0; i < out.size(); ++i)
            {
                const double y = h2.process (h1.process (out[i]));
                const double t = (double) ((long) i - D) / sr;
                if (t >= a && t < b) { e += y * y; ++cnt; }
            }
            return 10.0 * std::log10 (e / (double) std::max<size_t> (cnt, 1) + 1e-20);
        };
        auto runChain = [&] (bool guardOn, double* diffDb)
        {
            ama::ChainParams p; p.makeupDb = 12.0f; p.guardOn = guardOn; p.guardLowCeilDb = -5.6f; p.guardHighCeilDb = -9.9f;
            ama::Chain c; c.prepare (sr); c.setParams (p); const int D = c.latency();
            std::vector<float> ol = l, orr = r; ol.resize (N + (size_t) D, 0.0f); orr.resize (N + (size_t) D, 0.0f);
            c.process (ol.data(), orr.data(), (int) ol.size());
            double on = 0, off = 0; int k = 0;
            for (int s0 : { 0, 2, 4 }) { on += highLevelDb (ol, D, s0 + 0.3, s0 + 0.9); off += highLevelDb (ol, D, s0 + 1.3, s0 + 1.9); ++k; }
            *diffDb = (off - on) / k;                       // насколько верх громче, когда бас пропал
        };
        double diffOff = 0, diffOn = 0; runChain (false, &diffOff); runChain (true, &diffOn);
        CHECK (diffOff > 3.0, "bass guard test setup: WITHOUT guard the rest is %.1f dB louder when the bass drops out (the problem)", diffOff);
        CHECK (diffOn < 1.2 && diffOn < diffOff - 2.0, "bass guard: WITH guard the rest changes only %.2f dB when the bass drops out", diffOn);

        // полный Analyze & Fix на таком треке: то же требование
        auto pl = ama::planFix (l.data(), r.data(), (int) N, sr, 0, -10.0, 0.8);
        ama::Chain c; c.prepare (sr); c.setParams (pl.params); const int D = c.latency();
        std::vector<float> ol = l, orr = r; ol.resize (N + (size_t) D, 0.0f); orr.resize (N + (size_t) D, 0.0f); c.process (ol.data(), orr.data(), (int) ol.size());
        double on = 0, off = 0; for (int s0 : { 0, 2, 4 }) { on += highLevelDb (ol, D, s0 + 0.3, s0 + 0.9); off += highLevelDb (ol, D, s0 + 1.3, s0 + 1.9); }
        CHECK (pl.ok && pl.params.guardOn && std::abs ((off - on) / 3.0) < 1.5, "Fix on a bass-dropout track: guard enabled, rest changes only %.2f dB between bass on/off", (off - on) / 3.0);
        bool logged = false; for (auto& s : pl.log) if (s.rfind ("Bass guard", 0) == 0) logged = true;
        CHECK (logged, "Fix: the 'Bass guard' change is listed in the log");
    }
    {   // выключенный guard = чистая задержка
        const double sr = 48000.0; ama::BassGuard g; g.prepare (sr); g.set (false, 150.0f, -4.5f, -8.0f);
        auto x = sine (300, 0.5, 1.0, sr); const int D = g.latency(); std::vector<float> a = x, b = x; a.resize (x.size() + (size_t) D, 0.0f); b.resize (a.size(), 0.0f);
        g.process (a.data(), b.data(), (int) a.size());
        double d = 0; for (size_t i = 0; i < x.size(); ++i) d = std::max (d, (double) std::abs (a[i + (size_t) D] - x[i]));
        CHECK (d < 1e-6, "bass guard: switched off = clean delay (max diff %.2e)", d);
    }
    {   // sidechain high-pass: бас не включает компрессор
        const double sr = 48000.0; auto x = sine (60, 0.5, 4.0, sr);
        double gr[2];
        for (int k = 0; k < 2; ++k)
        {
            ama::Compressor c; c.prepare (sr); c.set (true, -18.0f, 2.0f, 30.0f, 150.0f, 6.0f, k == 0 ? 0.0f : 150.0f);
            auto y = x, y2 = x; c.process (y.data(), y2.data(), (int) y.size());
            gr[k] = -ama::linToDb (rmsOf (y, (size_t) (3 * sr), y.size()) / rmsOf (x, (size_t) (3 * sr), x.size()));
        }
        CHECK (gr[0] > 3.0 && gr[1] < 0.5, "compressor sidechain: 60 Hz bass gives %.1f dB GR without HP and %.2f dB with 150 Hz HP", gr[0], gr[1]);
    }
    {   // старые сохранения проекта (без Bass guard) читаются
        ama::ChainParams p; p.inputGainDb = -2.0f; p.makeupDb = 3.0f; p.guardOn = true;
        std::string s = p.serialize(); size_t cut = s.size(); for (int i = 0; i < 5; ++i) cut = s.rfind (' ', cut - 2);
        ama::ChainParams q; const bool ok = ama::ChainParams::deserialize (s.substr (0, cut + 1), q);
        ama::ChainParams q2; const bool ok2 = ama::ChainParams::deserialize (s, q2);
        CHECK (ok && ! q.guardOn && std::abs (q.makeupDb - 3.0f) < 1e-3 && ok2 && q2.guardOn, "state: old project format (without Bass guard) still loads, new one keeps guard");
    }

    // ---------------- Analyze & Fix целиком
    {
        const double sr = 48000.0; const size_t N = (size_t) (20 * sr);
        auto target = [] (int prof) { return [prof] (double f) { return ama::anchorDb (ama::getProfile (prof), f); }; };
        // 1) трек, ИДЕАЛЬНО совпадающий с профилем Pop: EQ почти не должен вмешиваться
        auto n1 = shapedNoise (target (0), sr, 11), n2 = shapedNoise (target (0), sr, 12);
        std::vector<float> l (n1.begin(), n1.begin() + (long) N), r (n2.begin(), n2.begin() + (long) N);
        for (size_t i = 0; i < N; ++i) { float m = 0.8f * l[i], s = 0.2f * r[i]; l[i] = m + s; r[i] = m - s; }
        auto plan = ama::planFix (l.data(), r.data(), (int) N, sr, 0, -9.0, 1.0);
        double maxEq = 0; for (int j = 0; j < ama::kNumEq; ++j) maxEq = std::max (maxEq, (double) std::abs (plan.params.eqGainDb[j]));
        CHECK (plan.ok && maxEq <= 1.0, "Fix: balanced track -> EQ stays near flat (max |gain| %.1f dB)", maxEq);

        // 2) трек с лишним басом (+7 дБ ниже ~160 Гц) и срезанным верхом: EQ должен убрать бас и поднять верх
        auto bassy = [] (double f) { return ama::anchorDb (ama::getProfile (0), f) + (f < 160.0 ? 7.0 : 0.0) - (f > 6000.0 ? 5.0 : 0.0); };
        auto b1 = shapedNoise (bassy, sr, 21), b2 = shapedNoise (bassy, sr, 22);
        std::vector<float> bl (b1.begin(), b1.begin() + (long) N), br (b2.begin(), b2.begin() + (long) N);
        for (size_t i = 0; i < N; ++i) { float m = 0.8f * bl[i], s = 0.2f * br[i]; bl[i] = m + s; br[i] = m - s; }
        auto pb = ama::planFix (bl.data(), br.data(), (int) N, sr, 0, -9.0, 1.0);
        CHECK (pb.ok && pb.params.eqGainDb[0] <= -2.0f && pb.params.eqGainDb[1] <= -2.0f, "Fix: excess bass -> EQ cuts low bands (%.1f / %.1f dB)", pb.params.eqGainDb[0], pb.params.eqGainDb[1]);
        CHECK (pb.params.eqGainDb[8] >= 1.5f, "Fix: dull top end -> high shelf boosts (%.1f dB)", pb.params.eqGainDb[8]);
        for (int j = 0; j < ama::kNumEq; ++j) CHECK (std::abs (pb.params.eqGainDb[j]) <= 6.0f && std::abs (pb.params.eqGainDb[j] * 2.0f - std::round (pb.params.eqGainDb[j] * 2.0f)) < 1e-4, "Fix: EQ band %d = %.1f dB within +-6, step 0.5", j, pb.params.eqGainDb[j]);

        // 3) итоговая громкость и true-peak: прогоняем ТУ ЖЕ цепочку независимо и сравниваем с предсказанием
        for (double tl : { -14.0, -9.0, -7.0 })
        {
            auto pr = ama::planFix (bl.data(), br.data(), (int) N, sr, 0, tl, 0.8);
            ama::Chain c; c.prepare (sr); c.setParams (pr.params);
            const int D = c.latency(); std::vector<float> ol (bl), orr (br); ol.resize (N + (size_t) D, 0.0f); orr.resize (N + (size_t) D, 0.0f);
            c.process (ol.data(), orr.data(), (int) ol.size());
            const double lufs = ama::integratedLufs (ol.data() + D, orr.data() + D, (int) N, sr), tp = ama::truePeakDb (ol.data() + D, orr.data() + D, (int) N);
            // тяжёлые цели (-7) на таком материале могут быть недостижимы без сильного лимитирования: тогда планировщик честно предупреждает
            const bool good = pr.reachedTarget ? std::abs (lufs - tl) < 0.5 : (lufs <= tl + 0.5 && lufs > tl - 4.0 && pr.log.back().rfind ("Note", 0) == 0);
            CHECK (pr.ok && good, "Fix: target %.0f LUFS -> chain output %.2f LUFS (reached=%d)", tl, lufs, (int) pr.reachedTarget);
            CHECK (std::abs (lufs - pr.predLufs) < 0.15, "Fix: planner prediction %.2f matches real chain %.2f LUFS", pr.predLufs, lufs);
            CHECK (tp <= -0.9, "Fix: target %.0f LUFS -> true-peak %.2f dBTP (ceiling -1.0)", tl, tp);
        }
        // 4) Intensity = 0: никакой обработки, кроме громкости
        auto p0 = ama::planFix (bl.data(), br.data(), (int) N, sr, 0, -9.0, 0.0);
        double e0 = 0; for (int j = 0; j < ama::kNumEq; ++j) e0 += std::abs (p0.params.eqGainDb[j]);
        CHECK (e0 == 0.0 && ! p0.params.compOn && ! p0.params.monoMakerOn && p0.params.sideGain == 1.0f, "Fix: Intensity 0 -> EQ/comp/stereo untouched");
        // 5) тишина и короткий кусок
        std::vector<float> z (N, 0.0f); auto pz = ama::planFix (z.data(), z.data(), (int) N, sr, 0, -9.0, 1.0);
        CHECK (! pz.ok && ! pz.error.empty(), "Fix: silence is rejected ('%s')", pz.error.c_str());
        // 6) все три профиля работают
        for (int pi = 0; pi < 3; ++pi) { auto pp = ama::planFix (bl.data(), br.data(), (int) N, sr, pi, -9.0, 0.7); CHECK (pp.ok && ! pp.log.empty(), "Fix: profile %s -> %d changes logged", ama::getProfile (pi).name, (int) pp.log.size()); }
    }

    std::printf (failures ? "\n%d TEST(S) FAILED\n" : "\nALL TESTS PASSED\n", failures);
    return failures ? 1 : 0;
}
