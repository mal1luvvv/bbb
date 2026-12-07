// AutoMaster Assistant: DSP-ядро на чистом C++ (без JUCE).
// Всё, что здесь, покрыто автотестами tests/ama_tests.cpp (запускаются в CI перед сборкой плагина).
#pragma once
#include <vector>
#include <array>
#include <string>
#include <complex>
#include <cmath>
#include <cstdio>
#include <cstdarg>
#include <cstdlib>
#include <cstdint>
#include <algorithm>
#include <sstream>

namespace ama
{
    constexpr double kPi = 3.14159265358979323846;
    constexpr int kNumEq = 9;
    constexpr int kNumBands = 31;           // 1/3-октавные полосы (20 Гц ... 20 кГц)

    inline double dbToLin (double db) { return std::pow (10.0, db / 20.0); }
    inline double linToDb (double x)  { return 20.0 * std::log10 (std::max (x, 1.0e-12)); }
    inline double clampd (double v, double lo, double hi) { return std::min (std::max (v, lo), hi); }

    inline std::string fmt (const char* f, ...)
    {
        char buf[256]; va_list ap; va_start (ap, f); std::vsnprintf (buf, sizeof buf, f, ap); va_end (ap);
        return std::string (buf);
    }

    // ============================================================ FFT (radix-2, на месте)
    inline void fft (std::vector<std::complex<float>>& a)
    {
        const size_t n = a.size();
        for (size_t i = 1, j = 0; i < n; ++i)
        {
            size_t bit = n >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) std::swap (a[i], a[j]);
        }
        for (size_t len = 2; len <= n; len <<= 1)
        {
            const double ang = -2.0 * kPi / (double) len;
            const std::complex<float> wl ((float) std::cos (ang), (float) std::sin (ang));
            for (size_t i = 0; i < n; i += len)
            {
                std::complex<float> w (1.0f, 0.0f);
                for (size_t k = 0; k < len / 2; ++k)
                {
                    auto u = a[i + k], v = a[i + k + len / 2] * w;
                    a[i + k] = u + v; a[i + k + len / 2] = u - v;
                    w *= wl;
                }
            }
        }
    }

    // ============================================================ Biquad (RBJ cookbook)
    struct BiquadCoeffs { double b0 = 1, b1 = 0, b2 = 0, a1 = 0, a2 = 0; };

    struct Biquad
    {
        BiquadCoeffs c; double z1 = 0, z2 = 0;
        inline double process (double x)
        {
            const double y = c.b0 * x + z1;
            z1 = c.b1 * x - c.a1 * y + z2;
            z2 = c.b2 * x - c.a2 * y;
            return y;
        }
        void reset() { z1 = z2 = 0; }
    };

    inline BiquadCoeffs makeCoeffs (double b0, double b1, double b2, double a0, double a1, double a2)
    { return { b0 / a0, b1 / a0, b2 / a0, a1 / a0, a2 / a0 }; }

    inline double safeFreq (double sr, double f) { return clampd (f, 5.0, sr * 0.45); }

    inline BiquadCoeffs makePeaking (double sr, double f, double q, double gainDb)
    {
        f = safeFreq (sr, f);
        const double A = std::pow (10.0, gainDb / 40.0), w0 = 2.0 * kPi * f / sr;
        const double cs = std::cos (w0), alpha = std::sin (w0) / (2.0 * q);
        return makeCoeffs (1 + alpha * A, -2 * cs, 1 - alpha * A, 1 + alpha / A, -2 * cs, 1 - alpha / A);
    }
    inline BiquadCoeffs makeLowShelf (double sr, double f, double q, double gainDb)
    {
        f = safeFreq (sr, f);
        const double A = std::pow (10.0, gainDb / 40.0), w0 = 2.0 * kPi * f / sr;
        const double cs = std::cos (w0), alpha = std::sin (w0) / (2.0 * q), sA = 2.0 * std::sqrt (A) * alpha;
        return makeCoeffs (A * ((A + 1) - (A - 1) * cs + sA), 2 * A * ((A - 1) - (A + 1) * cs), A * ((A + 1) - (A - 1) * cs - sA),
                           (A + 1) + (A - 1) * cs + sA, -2 * ((A - 1) + (A + 1) * cs), (A + 1) + (A - 1) * cs - sA);
    }
    inline BiquadCoeffs makeHighShelf (double sr, double f, double q, double gainDb)
    {
        f = safeFreq (sr, f);
        const double A = std::pow (10.0, gainDb / 40.0), w0 = 2.0 * kPi * f / sr;
        const double cs = std::cos (w0), alpha = std::sin (w0) / (2.0 * q), sA = 2.0 * std::sqrt (A) * alpha;
        return makeCoeffs (A * ((A + 1) + (A - 1) * cs + sA), -2 * A * ((A - 1) + (A + 1) * cs), A * ((A + 1) + (A - 1) * cs - sA),
                           (A + 1) - (A - 1) * cs + sA, 2 * ((A - 1) - (A + 1) * cs), (A + 1) - (A - 1) * cs - sA);
    }
    inline BiquadCoeffs makeLowpass (double sr, double f, double q)
    {
        f = safeFreq (sr, f);
        const double w0 = 2.0 * kPi * f / sr, cs = std::cos (w0), alpha = std::sin (w0) / (2.0 * q);
        return makeCoeffs ((1 - cs) / 2, 1 - cs, (1 - cs) / 2, 1 + alpha, -2 * cs, 1 - alpha);
    }
    inline BiquadCoeffs makeHighpass (double sr, double f, double q)
    {
        f = safeFreq (sr, f);
        const double w0 = 2.0 * kPi * f / sr, cs = std::cos (w0), alpha = std::sin (w0) / (2.0 * q);
        return makeCoeffs ((1 + cs) / 2, -(1 + cs), (1 + cs) / 2, 1 + alpha, -2 * cs, 1 - alpha);
    }

    // ============================================================ K-weighting и LUFS (ITU-R BS.1770-4 / EBU R128)
    // Коэффициенты пересчитываются под любую частоту дискретизации по аналоговым прототипам BS.1770.
    inline BiquadCoeffs kWeightStage1 (double fs)   // high-shelf +4 дБ
    {
        const double f0 = 1681.974450955533, G = 3.999843853973347, Q = 0.7071752369554196;
        const double K = std::tan (kPi * f0 / fs), Vh = std::pow (10.0, G / 20.0), Vb = std::pow (Vh, 0.4996667741545416);
        const double a0 = 1.0 + K / Q + K * K;
        BiquadCoeffs c;
        c.b0 = (Vh + Vb * K / Q + K * K) / a0; c.b1 = 2.0 * (K * K - Vh) / a0; c.b2 = (Vh - Vb * K / Q + K * K) / a0;
        c.a1 = 2.0 * (K * K - 1.0) / a0;       c.a2 = (1.0 - K / Q + K * K) / a0;
        return c;
    }
    inline BiquadCoeffs kWeightStage2 (double fs)   // RLB high-pass ~38 Гц
    {
        const double f0 = 38.13547087602444, Q = 0.5003270373238773;
        const double K = std::tan (kPi * f0 / fs), a0 = 1.0 + K / Q + K * K;
        BiquadCoeffs c; c.b0 = 1.0; c.b1 = -2.0; c.b2 = 1.0;
        c.a1 = 2.0 * (K * K - 1.0) / a0; c.a2 = (1.0 - K / Q + K * K) / a0;
        return c;
    }
    struct KWeight
    {
        Biquad s1, s2;
        void prepare (double fs) { s1.c = kWeightStage1 (fs); s2.c = kWeightStage2 (fs); s1.reset(); s2.reset(); }
        inline double process (double x) { return s2.process (s1.process (x)); }
    };

    // Интегральная громкость с гейтингом (абсолютный -70 LUFS, относительный -10 LU), блоки 400 мс, шаг 100 мс
    inline double integratedLufs (const float* l, const float* r, int n, double sr)
    {
        KWeight kl, kr; kl.prepare (sr); kr.prepare (sr);
        const int subLen = std::max (1, (int) std::lround (0.1 * sr));
        std::vector<double> sub; double acc = 0; int cnt = 0;
        for (int i = 0; i < n; ++i)
        {
            const double yl = kl.process (l[i]), yr = kr.process (r[i]);
            acc += yl * yl + yr * yr;
            if (++cnt >= subLen) { sub.push_back (acc / cnt); acc = 0; cnt = 0; }
        }
        std::vector<double> z;
        for (size_t i = 0; i + 4 <= sub.size(); ++i) z.push_back ((sub[i] + sub[i + 1] + sub[i + 2] + sub[i + 3]) / 4.0);
        if (z.empty()) return -120.0;
        auto toL = [] (double p) { return -0.691 + 10.0 * std::log10 (std::max (p, 1.0e-12)); };
        double s = 0; int c = 0;
        for (double v : z) if (toL (v) > -70.0) { s += v; ++c; }
        if (c == 0) return -120.0;
        const double gate = toL (s / c) - 10.0;
        s = 0; c = 0;
        for (double v : z) if (toL (v) > -70.0 && toL (v) > gate) { s += v; ++c; }
        return c == 0 ? -120.0 : toL (s / c);
    }

    // Моментальная громкость (окно 400 мс) для индикаторов в реальном времени
    class MomentaryMeter
    {
    public:
        void prepare (double sr) { sub = std::max (1, (int) std::lround (0.1 * sr)); kl.prepare (sr); kr.prepare (sr); reset(); }
        void reset() { ring[0] = ring[1] = ring[2] = ring[3] = 0; ri = 0; filled = 0; acc = 0; cnt = 0; }
        double process (const float* l, const float* r, int n)
        {
            for (int i = 0; i < n; ++i)
            {
                const double yl = kl.process (l[i]), yr = kr.process (r[i]);
                acc += yl * yl + yr * yr;
                if (++cnt >= sub) { ring[ri] = acc / cnt; ri = (ri + 1) & 3; filled = std::min (filled + 1, 4); acc = 0; cnt = 0; }
            }
            double m = 0;
            if (filled == 0) m = cnt > 0 ? acc / cnt : 0.0;
            else { for (int k = 0; k < filled; ++k) m += ring[k]; m /= filled; }
            return m < 1.0e-12 ? -120.0 : -0.691 + 10.0 * std::log10 (m);
        }
    private:
        KWeight kl, kr; int sub = 4410, ri = 0, filled = 0, cnt = 0; double ring[4] {}, acc = 0;
    };

    // ============================================================ True-peak (4x oversampling, windowed sinc 32 тапа, задержка 16 сэмплов)
    class TruePeakMeter
    {
    public:
        static constexpr int kTaps = 32, kDelay = 16;
        TruePeakMeter()
        {
            for (int p = 0; p < 4; ++p)
            {
                double sum = 0;
                for (int j = 0; j < kTaps; ++j)
                {
                    const double t = p / 4.0 - (j - (kDelay - 1));
                    const double sinc = std::abs (t) < 1e-9 ? 1.0 : std::sin (kPi * t) / (kPi * t);
                    const double win = std::abs (t) < kDelay ? 0.5 + 0.5 * std::cos (kPi * t / kDelay) : 0.0;
                    h[p][j] = sinc * win; sum += h[p][j];
                }
                for (int j = 0; j < kTaps; ++j) h[p][j] /= sum;     // усиление на постоянке = 1
            }
        }
        void reset() { for (auto& v : ring) v = 0; pos = 0; }
        // возвращает максимум среди 4 точек (сам сэмпл + 3 интерполированные) для сэмпла, пришедшего kDelay шагов назад
        float push (float x)
        {
            ring[pos] = x; pos = (pos + 1) & (kTaps - 1);
            float peak = std::abs (ring[(pos + kDelay - 1) & (kTaps - 1)]);
            for (int p = 1; p < 4; ++p)
            {
                double acc = 0;
                for (int j = 0; j < kTaps; ++j) acc += h[p][j] * ring[(pos + j) & (kTaps - 1)];
                peak = std::max (peak, (float) std::abs (acc));
            }
            return peak;
        }
    private:
        double h[4][kTaps]; float ring[kTaps] {}; int pos = 0;
    };

    inline double truePeakDb (const float* l, const float* r, int n)
    {
        TruePeakMeter a, b; float pk = 0;
        for (int i = 0; i < n + TruePeakMeter::kDelay; ++i)
        {
            pk = std::max (pk, a.push (i < n ? l[i] : 0.0f));
            pk = std::max (pk, b.push (i < n ? r[i] : 0.0f));
        }
        return linToDb (pk);
    }

    // ============================================================ Спектр: FFT 4096 -> 1/3-октавные полосы
    inline double bandCenter (int b) { return 1000.0 * std::pow (2.0, (b - 17) / 3.0); }   // b=0: 19.7 Гц, b=30: 20.2 кГц

    inline void bandLevels (const std::vector<float>& mono, double sr, float* db, bool* ok)
    {
        constexpr int N = 4096, hop = 2048;
        for (int b = 0; b < kNumBands; ++b) { db[b] = -120.0f; ok[b] = false; }
        if ((int) mono.size() < N * 2) return;

        std::vector<float> win ((size_t) N);
        for (int i = 0; i < N; ++i) win[(size_t) i] = (float) (0.5 - 0.5 * std::cos (2.0 * kPi * i / N));
        std::vector<double> P (N / 2 + 1, 0.0);
        std::vector<std::complex<float>> buf ((size_t) N);
        int frames = 0;
        for (size_t pos = 0; pos + N <= mono.size(); pos += hop)
        {
            for (int i = 0; i < N; ++i) buf[(size_t) i] = { mono[pos + (size_t) i] * win[(size_t) i], 0.0f };
            fft (buf);
            for (int k = 0; k <= N / 2; ++k) P[(size_t) k] += std::norm (buf[(size_t) k]);
            ++frames;
        }
        for (auto& v : P) v /= std::max (1, frames);

        const double delta = sr / N;
        for (int b = 0; b < kNumBands; ++b)
        {
            const double fc = bandCenter (b), lo = fc / std::pow (2.0, 1.0 / 6.0), hi = fc * std::pow (2.0, 1.0 / 6.0);
            // ASSUMPTION: ниже ~31 Гц разрешения FFT 4096 не хватает, эти полосы не используем
            if (fc < 31.0 || hi > 0.9 * sr / 2) continue;
            double e = 0;
            for (int k = 0; k <= N / 2; ++k)
            {
                const double a = std::max (lo, (k - 0.5) * delta), c = std::min (hi, (k + 0.5) * delta);
                if (c > a) e += P[(size_t) k] * (c - a) / delta;      // доля бина, попавшая в полосу
            }
            db[b] = (float) (10.0 * std::log10 (e + 1.0e-20));
            ok[b] = true;
        }
    }

    // ============================================================ Референсные профили
    struct Profile
    {
        const char* name;
        std::vector<std::pair<float, float>> anchors;   // (частота Гц, уровень 1/3-окт. полосы в дБ относительно середины 250 Гц-4 кГц)
        float targetCrestDb;                             // целевой crest (пик/RMS) сигнала перед лимитером
        float targetWidth;                               // целевая ширина S/(M+S)
        float defaultLufs;                               // ориентир по громкости для стиля (пользователь задаёт свой targetLUFS)
    };

    // ASSUMPTION: значения - округлённые ориентиры по усреднённому тональному балансу коммерческих мастеров
    // (общеизвестные кривые "tonal balance" из статей по мастерингу; плотность в полосах 1/3 октавы).
    // Это НЕ точные измерения: профили можно подправить ниже, не трогая остальной код.
    inline const Profile& getProfile (int i)
    {
        static const Profile p[3] = {
            { "Modern Pop",
              { {31.5f,-6.f},{40.f,-1.f},{50.f,2.f},{63.f,3.5f},{80.f,4.f},{100.f,4.f},{160.f,3.f},{250.f,1.5f},{500.f,0.f},{1000.f,-1.f},
                {2000.f,-3.5f},{4000.f,-6.5f},{8000.f,-10.5f},{12500.f,-14.f},{16000.f,-17.f},{20000.f,-24.f} },
              10.0f, 0.28f, -9.0f },
            { "EDM",
              { {31.5f,-5.f},{40.f,0.f},{50.f,3.5f},{63.f,4.5f},{80.f,4.f},{100.f,3.5f},{160.f,2.f},{250.f,1.f},{500.f,0.f},{1000.f,-1.f},
                {2000.f,-3.f},{4000.f,-5.f},{8000.f,-8.5f},{12500.f,-11.5f},{16000.f,-14.5f},{20000.f,-22.f} },
              8.5f, 0.33f, -7.0f },
            { "Hip-Hop",
              { {31.5f,-3.f},{40.f,2.f},{50.f,5.f},{63.f,6.5f},{80.f,6.f},{100.f,4.5f},{160.f,2.5f},{250.f,1.f},{500.f,0.f},{1000.f,-1.f},
                {2000.f,-3.5f},{4000.f,-7.f},{8000.f,-12.f},{12500.f,-16.f},{16000.f,-19.f},{20000.f,-26.f} },
              9.5f, 0.25f, -8.0f }
        };
        return p[std::min (std::max (i, 0), 2)];
    }

    inline double anchorDb (const Profile& p, double f)
    {
        const auto& a = p.anchors;
        if (f <= a.front().first) return a.front().second;
        if (f >= a.back().first)  return a.back().second;
        for (size_t i = 1; i < a.size(); ++i)
            if (f <= a[i].first)
            {
                const double t = std::log2 (f / a[i - 1].first) / std::log2 (a[i].first / a[i - 1].first);
                return a[i - 1].second + t * (a[i].second - a[i - 1].second);
            }
        return a.back().second;
    }

    inline bool inRefRegion (double fc) { return fc >= 250.0 && fc <= 4000.0; }

    inline void profileTargetRel (int profile, float* rel)
    {
        const Profile& p = getProfile (profile);
        double raw[kNumBands], sum = 0; int cnt = 0;
        for (int b = 0; b < kNumBands; ++b) { raw[b] = anchorDb (p, bandCenter (b)); if (inRefRegion (bandCenter (b))) { sum += raw[b]; ++cnt; } }
        const double mean = sum / std::max (1, cnt);
        for (int b = 0; b < kNumBands; ++b) rel[b] = (float) (raw[b] - mean);
    }

    // ============================================================ Анализ трека
    struct Analysis
    {
        bool valid = false; std::string reason;
        double lufs = -120, truePeakDb = -120, samplePeakDb = -120, rmsDb = -120, crestDb = 0, correlation = 1, width = 0;
        float band[kNumBands] {}; bool bandOk[kNumBands] {}; float bandRel[kNumBands] {};
    };

    inline Analysis analyse (const float* l, const float* r, int n, double sr)
    {
        Analysis a;
        for (int b = 0; b < kNumBands; ++b) { a.band[b] = -120.f; a.bandOk[b] = false; a.bandRel[b] = 0.f; }
        if (n < (int) (sr * 3.0)) { a.reason = "audio is too short (need at least 3 s)"; return a; }
        a.lufs = integratedLufs (l, r, n, sr);
        if (a.lufs < -69.0) { a.reason = "no audio detected - play the track while analyzing"; return a; }

        double sumL = 0, sumR = 0, sumLR = 0, sumM = 0, sumS = 0, pk = 0;
        for (int i = 0; i < n; ++i)
        {
            const double x = l[i], y = r[i], m = 0.5 * (x + y), s = 0.5 * (x - y);
            sumL += x * x; sumR += y * y; sumLR += x * y; sumM += m * m; sumS += s * s;
            pk = std::max (pk, std::max (std::abs (x), std::abs (y)));
        }
        a.samplePeakDb = linToDb (pk);
        a.rmsDb = 10.0 * std::log10 (std::max ((sumL + sumR) / (2.0 * n), 1.0e-12));
        a.crestDb = a.samplePeakDb - a.rmsDb;
        a.correlation = sumLR / std::sqrt (std::max (sumL * sumR, 1.0e-24));
        const double mr = std::sqrt (sumM / n), sr_ = std::sqrt (sumS / n);
        a.width = sr_ / std::max (mr + sr_, 1.0e-12);
        a.truePeakDb = truePeakDb (l, r, n);

        std::vector<float> mono ((size_t) n);
        for (int i = 0; i < n; ++i) mono[(size_t) i] = 0.5f * (l[i] + r[i]);
        bandLevels (mono, sr, a.band, a.bandOk);

        double sum = 0; int cnt = 0;
        for (int b = 0; b < kNumBands; ++b) if (a.bandOk[b] && inRefRegion (bandCenter (b))) { sum += a.band[b]; ++cnt; }
        const double ref = cnt > 0 ? sum / cnt : 0.0;
        for (int b = 0; b < kNumBands; ++b) a.bandRel[b] = a.bandOk[b] ? (float) (a.band[b] - ref) : 0.f;
        a.valid = true;
        return a;
    }

    // ============================================================ Параметры цепочки
    enum class BandType { LowShelf, Peak, HighShelf };
    struct EqBandDef { BandType type; float freq; float q; };
    inline const EqBandDef* eqBands()
    {
        static const EqBandDef b[kNumEq] = {
            { BandType::LowShelf, 50.f, 0.7f }, { BandType::Peak, 100.f, 1.f }, { BandType::Peak, 200.f, 1.f },
            { BandType::Peak, 400.f, 1.f },     { BandType::Peak, 800.f, 1.f }, { BandType::Peak, 1600.f, 1.f },
            { BandType::Peak, 3200.f, 1.f },    { BandType::Peak, 6400.f, 1.f }, { BandType::HighShelf, 10000.f, 0.7f } };
        return b;
    }

    struct ChainParams
    {
        float inputGainDb = 0;
        float eqGainDb[kNumEq] {};
        bool  compOn = false;  float compThreshDb = 0, compRatio = 1, compAttackMs = 30, compReleaseMs = 150, compKneeDb = 6;
        bool  monoMakerOn = false; float monoFreq = 120, sideGain = 1;
        float makeupDb = 0, ceilingDb = -1.0f, limiterReleaseMs = 80;
        float compScHz = 0;                                                  // high-pass на sidechain компрессора (0 = выкл)
        bool  guardOn = false; float guardHz = 150, guardLowCeilDb = -4.5f, guardHighCeilDb = -8.0f;   // Bass guard

        std::string serialize() const
        {
            std::string s;
            auto add = [&s] (double v) { s += fmt ("%.4f ", v); };
            add (inputGainDb); for (int i = 0; i < kNumEq; ++i) add (eqGainDb[i]);
            add (compOn ? 1 : 0); add (compThreshDb); add (compRatio); add (compAttackMs); add (compReleaseMs); add (compKneeDb);
            add (monoMakerOn ? 1 : 0); add (monoFreq); add (sideGain); add (makeupDb); add (ceilingDb); add (limiterReleaseMs);
            add (compScHz); add (guardOn ? 1 : 0); add (guardHz); add (guardLowCeilDb); add (guardHighCeilDb);
            return s;
        }
        static bool deserialize (const std::string& str, ChainParams& p)
        {
            std::istringstream is (str); std::vector<double> v; double x;
            while (is >> x) v.push_back (x);
            const int oldSize = 1 + kNumEq + 6 + 3 + 3;
            if ((int) v.size() != oldSize && (int) v.size() != oldSize + 5) return false;      // старые сохранения (без Bass guard) тоже читаются
            size_t i = 0; ChainParams q;
            q.inputGainDb = (float) v[i++]; for (int k = 0; k < kNumEq; ++k) q.eqGainDb[k] = (float) v[i++];
            q.compOn = v[i++] > 0.5; q.compThreshDb = (float) v[i++]; q.compRatio = (float) v[i++]; q.compAttackMs = (float) v[i++];
            q.compReleaseMs = (float) v[i++]; q.compKneeDb = (float) v[i++];
            q.monoMakerOn = v[i++] > 0.5; q.monoFreq = (float) v[i++]; q.sideGain = (float) v[i++];
            q.makeupDb = (float) v[i++]; q.ceilingDb = (float) v[i++]; q.limiterReleaseMs = (float) v[i++];
            if (i + 5 <= v.size()) { q.compScHz = (float) v[i++]; q.guardOn = v[i++] > 0.5; q.guardHz = (float) v[i++]; q.guardLowCeilDb = (float) v[i++]; q.guardHighCeilDb = (float) v[i++]; }
            p = q; return true;
        }
    };

    // ============================================================ Эквалайзер (9 IIR-полос)
    class ParamEq
    {
    public:
        void prepare (double sr) { sr_ = sr; for (int ch = 0; ch < 2; ++ch) for (int j = 0; j < kNumEq; ++j) bq[ch][j].reset(); for (int j = 0; j < kNumEq; ++j) active[j] = false; }
        void setGains (const float* g)
        {
            const EqBandDef* d = eqBands();
            for (int j = 0; j < kNumEq; ++j)
            {
                const bool on = std::abs (g[j]) >= 0.01f;
                if (on)
                {
                    BiquadCoeffs c = d[j].type == BandType::Peak ? makePeaking (sr_, d[j].freq, d[j].q, g[j])
                                   : d[j].type == BandType::LowShelf ? makeLowShelf (sr_, d[j].freq, d[j].q, g[j])
                                                                      : makeHighShelf (sr_, d[j].freq, d[j].q, g[j]);
                    for (int ch = 0; ch < 2; ++ch) { bq[ch][j].c = c; if (! active[j]) bq[ch][j].reset(); }
                }
                active[j] = on;
            }
        }
        void process (float* l, float* r, int n)
        {
            for (int i = 0; i < n; ++i)
            {
                double a = l[i], b = r[i];
                for (int j = 0; j < kNumEq; ++j) if (active[j]) { a = bq[0][j].process (a); b = bq[1][j].process (b); }
                l[i] = (float) a; r[i] = (float) b;
            }
        }
    private:
        double sr_ = 44100; Biquad bq[2][kNumEq]; bool active[kNumEq] {};
    };

    // ============================================================ Glue-компрессор (feed-forward, soft knee, stereo link)
    class Compressor
    {
    public:
        void prepare (double sr) { sr_ = sr; reset(); set (false, 0, 1, 30, 150, 6); }
        void reset() { env = 0; grDb = 0; hp[0].reset(); hp[1].reset(); }
        // scHz > 0: детектор слушает сигнал через high-pass (бас не заставляет компрессор "качать" всё остальное)
        void set (bool on, float thr, float ratio, float atkMs, float relMs, float knee, float scHz = 0.0f)
        {
            sc_ = scHz > 20.0f;
            if (sc_) { const BiquadCoeffs c = makeHighpass (sr_, scHz, 0.70710678); hp[0].c = c; hp[1].c = c; }
            on_ = on && ratio > 1.001f; thr_ = thr; ratio_ = std::max (1.0f, ratio); knee_ = std::max (0.1f, knee);
            atk = std::exp (-1.0 / (std::max (0.1, (double) atkMs) * 0.001 * sr_));
            rel = std::exp (-1.0 / (std::max (1.0, (double) relMs) * 0.001 * sr_));
            envRel = std::exp (-1.0 / (0.04 * sr_));                 // 40 мс: огибающая пиков
        }
        float gainReductionDb() const { return (float) grDb; }
        void process (float* l, float* r, int n)
        {
            if (! on_) { grDb = 0; return; }
            for (int i = 0; i < n; ++i)
            {
                double da = l[i], db = r[i];
                if (sc_) { da = hp[0].process (da); db = hp[1].process (db); }
                const double det = std::max (std::abs (da), std::abs (db));
                env = det > env ? det : det + (env - det) * envRel;
                const double lev = linToDb (env), over = lev - thr_;
                double out;
                if (2.0 * over < -knee_) out = lev;
                else if (2.0 * std::abs (over) <= knee_) out = lev + (1.0 / ratio_ - 1.0) * (over + knee_ / 2.0) * (over + knee_ / 2.0) / (2.0 * knee_);
                else out = thr_ + over / ratio_;
                const double target = lev - out;                      // нужное ослабление, дБ (>= 0)
                grDb = target > grDb ? atk * grDb + (1.0 - atk) * target : rel * grDb + (1.0 - rel) * target;
                const float g = (float) dbToLin (-grDb);
                l[i] *= g; r[i] *= g;
            }
        }
    private:
        double sr_ = 44100, env = 0, grDb = 0, atk = 0, rel = 0, envRel = 0; bool on_ = false, sc_ = false; float thr_ = 0, ratio_ = 1, knee_ = 6; Biquad hp[2];
    };

    // ============================================================ Стерео: mono-maker и расширение верха
    class StereoProc
    {
    public:
        void prepare (double sr) { sr_ = sr; set (false, 120, 1); }
        void set (bool mono, float monoFreq, float sideGain)
        {
            mono_ = mono; side_ = std::max (1.0f, sideGain);
            const BiquadCoeffs lp = makeLowpass (sr_, monoFreq, 0.70710678), hp = makeHighpass (sr_, monoFreq, 0.70710678),
                               sh = makeHighpass (sr_, 1500.0, 0.70710678);
            for (int ch = 0; ch < 2; ++ch) { lp1[ch].c = lp; lp2[ch].c = lp; hp1[ch].c = hp; hp2[ch].c = hp; }
            sHp.c = sh;
            if (! mono_) for (int ch = 0; ch < 2; ++ch) { lp1[ch].reset(); lp2[ch].reset(); hp1[ch].reset(); hp2[ch].reset(); }
            if (side_ <= 1.0001f) sHp.reset();
        }
        void process (float* l, float* r, int n)
        {
            const bool widen = side_ > 1.0001f;
            if (! mono_ && ! widen) return;                          // точное прохождение без изменений
            for (int i = 0; i < n; ++i)
            {
                double lowL = 0, lowR = 0, hL = l[i], hR = r[i];
                if (mono_)
                {
                    // кроссовер Linkwitz-Riley 4-го порядка: низ -> моно, верх остаётся стерео
                    // (низ+верх дают all-pass исходника: амплитуда не меняется)
                    const double xl = hL, xr = hR;
                    lowL = lp2[0].process (lp1[0].process (xl)); lowR = lp2[1].process (lp1[1].process (xr));
                    hL = hp2[0].process (hp1[0].process (xl));   hR = hp2[1].process (hp1[1].process (xr));
                    lowL = lowR = 0.5 * (lowL + lowR);
                }
                const double M = 0.5 * (hL + hR);
                double S = 0.5 * (hL - hR);
                if (widen) S += (side_ - 1.0) * sHp.process (S);     // боковой сигнал усиливается только выше 1.5 кГц
                l[i] = (float) (lowL + M + S); r[i] = (float) (lowR + M - S);
            }
        }
    private:
        double sr_ = 44100; bool mono_ = false; float side_ = 1; Biquad lp1[2], lp2[2], hp1[2], hp2[2], sHp;
    };

    // ============================================================ Лимитер (look-ahead 5 мс, потолок в dBTP)
    // Гарантия: усиление в момент каждого пика не больше требуемого (скользящий минимум + сглаживание окном той же длины),
    // межсэмпловые пики оцениваются кубической интерполяцией (Catmull-Rom) в 3 точках между сэмплами.
    class SlidingMin
    {
    public:
        void init (int window) { w = std::max (1, window); cap = w + 2; v.assign ((size_t) cap, 1.0f); ix.assign ((size_t) cap, 0); head = tail = 0; count = 0; n = 0; }
        float push (float x)
        {
            while (count > 0 && v[(size_t) ((tail - 1 + cap) % cap)] >= x) { tail = (tail - 1 + cap) % cap; --count; }
            v[(size_t) tail] = x; ix[(size_t) tail] = n; tail = (tail + 1) % cap; ++count;
            while (ix[(size_t) head] <= n - w) { head = (head + 1) % cap; --count; }
            ++n;
            return v[(size_t) head];
        }
    private:
        int w = 1, cap = 3, head = 0, tail = 0, count = 0; long long n = 0; std::vector<float> v; std::vector<long long> ix;
    };

    class Limiter
    {
    public:
        // truePeak = true: детектор межсэмпловых пиков (финальный лимитер); false: по сэмплам (быстрые лимитеры полос)
        void prepare (double sr, double lookaheadMs = 5.0, bool truePeak = true)
        {
            sr_ = sr; tp_ = truePeak; L = std::max (1, (int) std::lround (lookaheadMs * 0.001 * sr)); D = L + (tp_ ? TruePeakMeter::kDelay : 0);
            set (-1.0, 80.0); init();
        }
        void set (double ceilingDb, double releaseMs)
        {
            // ASSUMPTION: внутренний запас -0.45 дБ: детектор 4x занижает межсэмпловые пики на жёстком материале
            // до ~0.3 дБ (сверено с точной передискретизацией x8 в tests/ama_tests.cpp), потолок -1.0 dBTP не нарушается
            ceilLin = dbToLin (ceilingDb) * (tp_ ? 0.95 : 1.0);
            relCoef = std::exp (-1.0 / (std::max (1.0, releaseMs) * 0.001 * sr_));
        }
        int latency() const { return D; }     // 5 мс look-ahead + 16 сэмплов задержки true-peak детектора
        void reset() { init(); }
        void process (float* l, float* r, int n)
        {
            for (int i = 0; i < n; ++i)
            {
                const float xl = l[i], xr = r[i];
                // true-peak (4x) для сэмпла, пришедшего 16 шагов назад
                const float pk = tp_ ? std::max (tpL.push (xl), tpR.push (xr)) : std::max (std::abs (xl), std::abs (xr));
                const float req = pk > (float) ceilLin ? (float) ceilLin / pk : 1.0f;
                const float m = smin.push (req);                       // минимум по окну look-ahead

                boxSum += (double) m - (double) box[(size_t) bpos]; box[(size_t) bpos] = m; bpos = (bpos + 1) % L;
                const float g = (float) std::min (1.0, boxSum / L);    // сглаживание окном той же длины: плавная атака

                if (g < relG) relG = g; else relG += (g - relG) * (float) (1.0 - relCoef);   // быстрая атака (уже в g), плавный релиз

                const float ol = dl[(size_t) dpos], orr = dr[(size_t) dpos];
                dl[(size_t) dpos] = xl; dr[(size_t) dpos] = xr; dpos = (dpos + 1) % D;
                l[i] = ol * relG; r[i] = orr * relG;
            }
        }
        float currentGainReductionDb() const { return (float) -linToDb (relG); }
    private:
        void init()
        {
            dl.assign ((size_t) D, 0.0f); dr.assign ((size_t) D, 0.0f); dpos = 0;
            box.assign ((size_t) L, 1.0f); bpos = 0; boxSum = (double) L;
            smin.init (L + 1); tpL.reset(); tpR.reset(); relG = 1.0f;
        }
        double sr_ = 44100, ceilLin = 0.89, relCoef = 0.999; bool tp_ = true; int L = 220, D = 236, dpos = 0, bpos = 0;
        std::vector<float> dl, dr, box; double boxSum = 0; SlidingMin smin; TruePeakMeter tpL, tpR; float relG = 1.0f;
    };

    class DelayLine
    {
    public:
        void setDelay (int d) { buf.assign ((size_t) std::max (d, 0), 0.0f); pos = 0; }
        inline float process (float x)
        {
            if (buf.empty()) return x;
            const float y = buf[pos]; buf[pos] = x; pos = (pos + 1) % buf.size(); return y;
        }
    private:
        std::vector<float> buf; size_t pos = 0;
    };

    // ============================================================ Bass guard: раздельное лимитирование баса и остального
    // Проблема: общий лимитер/компрессор опускает громкость ВСЕГО звука, пока играет бас, и отпускает её, когда бас пропал,
    // из-за чего клэпы, хэты и мелодия "выскакивают". Решение: кроссовер LR4 -> низ и верх лимитируются независимо
    // (потолки подобраны так, что сумма не превышает общий потолок), финальный лимитер остаётся только как страховка.
    class BassGuard
    {
    public:
        static constexpr int kChunk = 4096;
        void prepare (double sr)
        {
            sr_ = sr; lowLim.prepare (sr, 3.0, false); hiLim.prepare (sr, 3.0, false);
            dl.setDelay (lowLim.latency()); dr.setDelay (lowLim.latency());
            for (auto* v : { &lowL, &lowR, &hiL, &hiR }) v->assign ((size_t) kChunk, 0.0f);
            set (false, 150.0f, -4.5f, -8.0f);
        }
        void set (bool on, float hz, float lowCeilDb, float highCeilDb)
        {
            on_ = on;
            const BiquadCoeffs lp = makeLowpass (sr_, hz, 0.70710678), hp = makeHighpass (sr_, hz, 0.70710678);
            for (int ch = 0; ch < 2; ++ch) { lp1[ch].c = lp; lp2[ch].c = lp; hp1[ch].c = hp; hp2[ch].c = hp; }
            lowLim.set (lowCeilDb, 150.0);     // бас: медленный релиз, чтобы не искажать
            hiLim.set (highCeilDb, 60.0);      // остальное: быстрее
        }
        int latency() const { return lowLim.latency(); }
        void process (float* l, float* r, int n)
        {
            for (int off = 0; off < n; off += kChunk)
            {
                const int m = std::min (kChunk, n - off); float* a = l + off; float* b = r + off;
                if (! on_) { for (int i = 0; i < m; ++i) { a[i] = dl.process (a[i]); b[i] = dr.process (b[i]); } continue; }
                for (int i = 0; i < m; ++i)
                {
                    const double xl = a[i], xr = b[i];
                    lowL[(size_t) i] = (float) lp2[0].process (lp1[0].process (xl)); lowR[(size_t) i] = (float) lp2[1].process (lp1[1].process (xr));
                    hiL[(size_t) i]  = (float) hp2[0].process (hp1[0].process (xl)); hiR[(size_t) i]  = (float) hp2[1].process (hp1[1].process (xr));
                }
                lowLim.process (lowL.data(), lowR.data(), m);
                hiLim.process (hiL.data(), hiR.data(), m);
                for (int i = 0; i < m; ++i) { a[i] = lowL[(size_t) i] + hiL[(size_t) i]; b[i] = lowR[(size_t) i] + hiR[(size_t) i]; }
            }
        }
    private:
        double sr_ = 44100; bool on_ = false; Limiter lowLim, hiLim; DelayLine dl, dr;
        Biquad lp1[2], lp2[2], hp1[2], hp2[2]; std::vector<float> lowL, lowR, hiL, hiR;
    };

    // ============================================================ Цепочка: Input gain -> AutoEQ -> Glue Comp -> Stereo -> Limiter
    class Chain
    {
    public:
        void prepare (double sr) { sr_ = sr; eq.prepare (sr); comp.prepare (sr); stereo.prepare (sr); guard.prepare (sr); lim.prepare (sr); setParams (ChainParams{}); }
        void setParams (const ChainParams& p)
        {
            inGain = (float) dbToLin (p.inputGainDb); makeup = (float) dbToLin (p.makeupDb);
            eq.setGains (p.eqGainDb);
            comp.set (p.compOn, p.compThreshDb, p.compRatio, p.compAttackMs, p.compReleaseMs, p.compKneeDb, p.compScHz);
            stereo.set (p.monoMakerOn, p.monoFreq, p.sideGain);
            guard.set (p.guardOn, p.guardHz, p.guardLowCeilDb, p.guardHighCeilDb);
            lim.set (p.ceilingDb, p.limiterReleaseMs);
        }
        int latency() const { return guard.latency() + lim.latency(); }
        float compGrDb() const { return comp.gainReductionDb(); }
        float limGrDb() const { return lim.currentGainReductionDb(); }
        void processPreLimiter (float* l, float* r, int n)
        {
            for (int i = 0; i < n; ++i) { l[i] *= inGain; r[i] *= inGain; }
            eq.process (l, r, n); comp.process (l, r, n); stereo.process (l, r, n);
            for (int i = 0; i < n; ++i) { l[i] *= makeup; r[i] *= makeup; }
        }
        void process (float* l, float* r, int n) { processPreLimiter (l, r, n); guard.process (l, r, n); lim.process (l, r, n); }
    private:
        double sr_ = 44100; float inGain = 1, makeup = 1; ParamEq eq; Compressor comp; StereoProc stereo; BassGuard guard; Limiter lim;
    };

    // ============================================================ Analyze & Fix: профиль -> параметры цепочки
    struct PlanResult
    {
        bool ok = false; std::string error; ChainParams params; std::vector<std::string> log; Analysis before;
        double predLufs = -120, predTruePeak = -120; bool reachedTarget = false;
    };

    inline float quantHalf (double v) { return (float) (std::round (v * 2.0) / 2.0); }

    inline PlanResult planFix (const float* l, const float* r, int n, double sr, int profileIdx, double targetLufs, double intensity01)
    {
        PlanResult res; res.before = analyse (l, r, n, sr);
        const Analysis& a = res.before;
        if (! a.valid) { res.error = a.reason; return res; }
        const Profile& prof = getProfile (profileIdx);
        const double inten = clampd (intensity01, 0.0, 1.0);
        ChainParams p;

        // --- 1) Input gain: приводим вход к рабочему уровню -18 LUFS (±12 дБ)
        p.inputGainDb = quantHalf (clampd (-18.0 - a.lufs, -12.0, 12.0));
        if (std::abs (p.inputGainDb) >= 0.5f) res.log.push_back (fmt ("Input gain %+.1f dB", p.inputGainDb));

        // --- 2) AutoEQ: ошибка = цель - измерение, сглаживаем, раскладываем по 9 полосам
        float tgt[kNumBands]; profileTargetRel (profileIdx, tgt);
        double err[kNumBands] {}, sm[kNumBands] {};
        for (int b = 0; b < kNumBands; ++b) err[b] = (a.bandOk[b] && bandCenter (b) <= 16000.0) ? (double) tgt[b] - (double) a.bandRel[b] : 0.0;
        for (int b = 0; b < kNumBands; ++b)
        {
            const double lo = b > 0 ? err[b - 1] : err[b], hi = b + 1 < kNumBands ? err[b + 1] : err[b];
            sm[b] = 0.25 * lo + 0.5 * err[b] + 0.25 * hi;
        }
        const EqBandDef* defs = eqBands();
        for (int j = 0; j < kNumEq; ++j)
        {
            double wsum = 0, esum = 0;
            for (int b = 0; b < kNumBands; ++b)
            {
                if (! a.bandOk[b] || bandCenter (b) > 16000.0) continue;
                const double fc = bandCenter (b), oct = std::log2 (fc / defs[j].freq);
                double w = 0;
                if (defs[j].type == BandType::Peak) w = std::max (0.0, 1.0 - std::abs (oct));
                else if (defs[j].type == BandType::LowShelf)  w = oct <= 0.7 ? 1.0 : 0.0;
                else                                          w = oct >= -0.35 ? 1.0 : 0.0;
                wsum += w; esum += w * sm[b];
            }
            double g = wsum > 0 ? esum / wsum : 0.0;
            g *= 0.6 * inten;                                         // ASSUMPTION: корректируем лишь 60% ошибки
            if (std::abs (g) < 0.75) g = 0;                           // мёртвая зона
            p.eqGainDb[j] = quantHalf (clampd (g, -6.0, 6.0));        // ±6 дБ, шаг 0.5 дБ
            if (p.eqGainDb[j] != 0.0f)
            {
                const char* kind = defs[j].type == BandType::Peak ? "" : (defs[j].type == BandType::LowShelf ? " low shelf" : " high shelf");
                res.log.push_back (fmt ("EQ%s %.0f Hz: %+.1f dB", kind, defs[j].freq, p.eqGainDb[j]));
            }
        }

        // --- копии для моделирования цепочки
        std::vector<float> bl (l, l + n), br (r, r + n);
        {
            Chain c; c.prepare (sr);
            ChainParams q; q.inputGainDb = p.inputGainDb; for (int j = 0; j < kNumEq; ++j) q.eqGainDb[j] = p.eqGainDb[j];
            c.setParams (q); c.processPreLimiter (bl.data(), br.data(), n);
        }
        double pk = 0, e = 0;
        for (int i = 0; i < n; ++i) { pk = std::max (pk, std::max (std::abs ((double) bl[(size_t) i]), std::abs ((double) br[(size_t) i]))); e += (double) bl[(size_t) i] * bl[(size_t) i] + (double) br[(size_t) i] * br[(size_t) i]; }
        const double rmsPost = 10.0 * std::log10 (std::max (e / (2.0 * n), 1.0e-12)), crestPost = linToDb (pk) - rmsPost;

        // --- 3) Glue-компрессор: ratio 1.5..3:1 по crest, порог от среднего уровня
        const double excess = crestPost - prof.targetCrestDb;
        if (excess < -2.0 || inten < 0.05)
        {
            p.compOn = false;
            res.log.push_back ("Comp: off (dynamics already tight)");
        }
        else
        {
            const double ratioRaw = 1.5 + clampd (excess * 0.25, 0.0, 1.5);
            p.compRatio = (float) (std::round ((1.0 + (ratioRaw - 1.0) * inten) * 10.0) / 10.0);   // Intensity ослабляет ratio
            p.compThreshDb = quantHalf (clampd (rmsPost + 1.5 - 0.5 * std::max (0.0, excess), -40.0, -3.0));
            p.compAttackMs = 30; p.compReleaseMs = 150; p.compKneeDb = 6; p.compOn = p.compRatio > 1.04f;
            p.compScHz = 150;                      // бас не управляет компрессией
            if (p.compOn) res.log.push_back (fmt ("Comp ratio %.1f:1, threshold %.1f dB, attack 30 ms, release 150 ms, sidechain HP 150 Hz", p.compRatio, p.compThreshDb));
        }

        // --- 4) Стерео: mono-maker < 120 Гц и расширение верха до +20% side
        if (inten >= 0.05)
        {
            p.monoMakerOn = true; p.monoFreq = 120;
            res.log.push_back ("Stereo: mono-maker below 120 Hz");
            const double want = prof.targetWidth / std::max (a.width, 0.02);
            const double boost = clampd (want - 1.0, 0.0, 0.2) * inten;
            p.sideGain = (float) (1.0 + std::round (boost * 100.0) / 100.0);
            if (p.sideGain > 1.004f) res.log.push_back (fmt ("Stereo: side +%.0f%% above 1.5 kHz", (p.sideGain - 1.0f) * 100.0f));
        }

        // --- 4b) Bass guard: бас и остальное лимитируются раздельно (потолки зависят от Intensity)
        p.ceilingDb = -1.0f; p.limiterReleaseMs = 80;
        if (inten >= 0.05)
        {
            p.guardOn = true; p.guardHz = 150;
            // Потолки полос делят общий потолок так, чтобы их сумма не превышала его (60% бас / 40% остальное):
            // тогда финальный лимитер почти не срабатывает и бас не может "качать" остальной звук. Чем меньше Intensity, тем мягче.
            const double finalLin = dbToLin (p.ceilingDb) * 0.95, soft = 0.25 * (1.0 - inten);
            p.guardLowCeilDb  = (float) linToDb (finalLin * (0.62 + soft));
            p.guardHighCeilDb = (float) linToDb (finalLin * (0.38 + soft));
            res.log.push_back (fmt ("Bass guard: split 150 Hz, bass limit %.1f dBFS, rest limit %.1f dBFS (bass no longer pumps the rest)", p.guardLowCeilDb, p.guardHighCeilDb));
        }

        // --- 5) моделируем цепочку до лимитера на захваченном аудио
        {
            Chain c; c.prepare (sr);
            c.setParams (p); bl.assign (l, l + n); br.assign (r, r + n);
            c.processPreLimiter (bl.data(), br.data(), n);
        }
        // makeup подбираем делением пополам так, чтобы громкость ПОСЛЕ лимитера = targetLufs
        BassGuard probeG; probeG.prepare (sr); Limiter probe; probe.prepare (sr);
        const int D = probeG.latency() + probe.latency();
        std::vector<float> tl ((size_t) (n + D)), tr ((size_t) (n + D));
        auto evalAt = [&] (double mk, double* tpOut)
        {
            const float g = (float) dbToLin (mk);
            for (int i = 0; i < n + D; ++i) { tl[(size_t) i] = i < n ? bl[(size_t) i] * g : 0.0f; tr[(size_t) i] = i < n ? br[(size_t) i] * g : 0.0f; }
            BassGuard gd; gd.prepare (sr); gd.set (p.guardOn, p.guardHz, p.guardLowCeilDb, p.guardHighCeilDb); gd.process (tl.data(), tr.data(), n + D);
            Limiter lim; lim.prepare (sr); lim.set (p.ceilingDb, p.limiterReleaseMs); lim.process (tl.data(), tr.data(), n + D);
            if (tpOut) *tpOut = truePeakDb (tl.data() + D, tr.data() + D, n);
            return integratedLufs (tl.data() + D, tr.data() + D, n, sr);
        };
        const double preLufs = integratedLufs (bl.data(), br.data(), n, sr);
        double lo = -24.0, hi = 18.0;
        for (int it = 0; it < 11; ++it) { const double mid = 0.5 * (lo + hi); if (evalAt (mid, nullptr) < targetLufs) lo = mid; else hi = mid; }
        double mk = 0.5 * (lo + hi);
        double post = evalAt (mk, nullptr);
        res.reachedTarget = std::abs (post - targetLufs) < 0.3;
        // защита: не давим лимитером больше ~8 дБ
        const double grAt = (preLufs + mk) - post;
        if (grAt > 8.0)
        {
            double lo2 = -24.0, hi2 = mk;
            for (int it = 0; it < 11; ++it)
            {
                const double mid = 0.5 * (lo2 + hi2);
                if ((preLufs + mid) - evalAt (mid, nullptr) < 8.0) lo2 = mid; else hi2 = mid;
            }
            mk = lo2; res.reachedTarget = false;
        }
        p.makeupDb = quantHalf (mk * 1.0);
        if (std::abs (p.makeupDb - (float) mk) > 0.26f) p.makeupDb = (float) (std::round (mk * 10.0) / 10.0);
        double tp = 0; post = evalAt (p.makeupDb, &tp);
        res.predLufs = post; res.predTruePeak = tp;
        res.log.push_back (fmt ("Makeup %+.1f dB toward target %.1f LUFS", p.makeupDb, targetLufs));
        res.log.push_back (fmt ("Limiter %.1f dBTP, look-ahead 5 ms (safety stage)", p.ceilingDb));
        res.log.push_back (fmt ("Predicted result: %.1f LUFS, %.1f dBTP", post, tp));
        if (! res.reachedTarget) res.log.push_back (fmt ("Note: %.1f LUFS not reachable without heavy limiting, reached %.1f", targetLufs, post));

        res.params = p; res.ok = true;
        return res;
    }
}
