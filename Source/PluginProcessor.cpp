#include "PluginProcessor.h"
#include "PluginEditor.h"

juce::AudioProcessorValueTreeState::ParameterLayout AutoMasterProcessor::createLayout()
{
    juce::AudioProcessorValueTreeState::ParameterLayout layout;
    layout.add (std::make_unique<juce::AudioParameterBool> (juce::ParameterID { "bypass", 1 }, "Bypass", false));
    layout.add (std::make_unique<juce::AudioParameterChoice> (juce::ParameterID { "profile", 1 }, "Profile",
                                                              juce::StringArray { "Modern Pop", "EDM", "Hip-Hop" }, 0));
    layout.add (std::make_unique<juce::AudioParameterFloat> (juce::ParameterID { "target", 1 }, "Target LUFS",
                                                             juce::NormalisableRange<float> (-16.0f, -6.0f, 0.1f), -9.0f));
    layout.add (std::make_unique<juce::AudioParameterFloat> (juce::ParameterID { "intensity", 1 }, "Intensity",
                                                             juce::NormalisableRange<float> (0.0f, 100.0f, 1.0f), 70.0f));
    layout.add (std::make_unique<juce::AudioParameterFloat> (juce::ParameterID { "mix", 1 }, "Mix (Dry/Wet)",
                                                             juce::NormalisableRange<float> (0.0f, 100.0f, 1.0f), 100.0f));
    layout.add (std::make_unique<juce::AudioParameterChoice> (juce::ParameterID { "length", 1 }, "Analysis length",
                                                              juce::StringArray { "8 s", "15 s", "30 s" }, 1));
    return layout;
}

AutoMasterProcessor::AutoMasterProcessor()
    : AudioProcessor (BusesProperties()
                          .withInput  ("Input",  juce::AudioChannelSet::stereo(), true)
                          .withOutput ("Output", juce::AudioChannelSet::stereo(), true)),
      apvts (*this, nullptr, "STATE", createLayout())
{
}

AutoMasterProcessor::~AutoMasterProcessor()
{
    cancelPendingUpdate();
    pool.removeAllJobs (true, 5000);
}

bool AutoMasterProcessor::isBusesLayoutSupported (const BusesLayout& layouts) const
{
    // мастер-канал FL Studio всегда стерео
    return layouts.getMainInputChannelSet()  == juce::AudioChannelSet::stereo()
        && layouts.getMainOutputChannelSet() == juce::AudioChannelSet::stereo();
}

void AutoMasterProcessor::prepareToPlay (double sr, int samplesPerBlock)
{
    pool.removeAllJobs (true, 5000);               // если шёл анализ - завершаем, буферы будут пересозданы
    sampleRate = sr; maxBlock = juce::jmax (64, samplesPerBlock);

    chain.prepare (sr);
    { const juce::ScopedLock sl (slotLock); chain.setParams (slots[activeSlot.load()]); }
    mIn.prepare (sr); mOut.prepare (sr); tpL.reset(); tpR.reset();

    const int lat = chain.latency();                // look-ahead лимитера, компенсируется хостом
    setLatencySamples (lat);
    dryL.setDelay (lat); dryR.setDelay (lat);
    dryBufL.assign ((size_t) maxBlock, 0.0f); dryBufR.assign ((size_t) maxBlock, 0.0f);

    capL.assign ((size_t) (30.0 * sr) + 1, 0.0f); capR.assign ((size_t) (30.0 * sr) + 1, 0.0f);   // до 30 с входного звука
    capPos = 0; capProgress = 0.0f; state.store (0);

    const bool bypass = *apvts.getRawParameterValue ("bypass") > 0.5f;
    wetAmt = bypass ? 0.0f : *apvts.getRawParameterValue ("mix") * 0.01f;
    wetCoef = (float) (1.0 - std::exp (-1.0 / (0.005 * sr)));   // плавное переключение Bypass/Mix, ~5 мс
}

void AutoMasterProcessor::captureBlock (const float* l, const float* r, int n)
{
    if (state.load() != 1) return;
    int pos = capPos.load(); const int target = capTarget.load();
    if (target > (int) capL.size()) return;
    const int cnt = juce::jmin (n, target - pos);
    if (cnt > 0)
    {
        std::copy (l, l + cnt, capL.begin() + pos); std::copy (r, r + cnt, capR.begin() + pos);
        pos += cnt; capPos.store (pos); capProgress.store ((float) pos / (float) target);
    }
    if (pos >= target) { state.store (2); triggerAsyncUpdate(); }
}

void AutoMasterProcessor::processBlock (juce::AudioBuffer<float>& buffer, juce::MidiBuffer&)
{
    juce::ScopedNoDenormals noDenormals;
    if (buffer.getNumChannels() < 2) return;
    const int total = buffer.getNumSamples();
    float* L = buffer.getWritePointer (0);
    float* R = buffer.getWritePointer (1);

    // новые параметры цепочки применяем в начале блока
    if (paramsDirty.load())
    {
        juce::SpinLock::ScopedTryLockType tl (paramLock);
        if (tl.isLocked()) { chain.setParams (pending); paramsDirty.store (false); }
    }

    const bool bypass = *apvts.getRawParameterValue ("bypass") > 0.5f;
    const float wetTarget = bypass ? 0.0f : *apvts.getRawParameterValue ("mix") * 0.01f;
    float blockTp = 0.0f;

    for (int done = 0; done < total;)
    {
        const int n = juce::jmin (total - done, maxBlock);
        float* l = L + done; float* r = R + done;

        captureBlock (l, r, n);                                    // анализ всегда идёт по СУХОМУ входу
        inLufs.store ((float) mIn.process (l, r, n));

        for (int i = 0; i < n; ++i) { dryBufL[(size_t) i] = dryL.process (l[i]); dryBufR[(size_t) i] = dryR.process (r[i]); }
        chain.process (l, r, n);                                   // цепочка всегда работает (состояние фильтров не теряется)

        for (int i = 0; i < n; ++i)
        {
            wetAmt += (wetTarget - wetAmt) * wetCoef;
            l[i] = dryBufL[(size_t) i] * (1.0f - wetAmt) + l[i] * wetAmt;
            r[i] = dryBufR[(size_t) i] * (1.0f - wetAmt) + r[i] * wetAmt;
            blockTp = juce::jmax (blockTp, tpL.push (l[i]), tpR.push (r[i]));
        }
        outLufs.store ((float) mOut.process (l, r, n));
        done += n;
    }
    if (blockTp > tpPeak.load()) tpPeak.store (blockTp);
}

// ---------------------------------------------------------------- анализ и автонастройка
void AutoMasterProcessor::setStatus (const std::string& s)
{
    { const juce::ScopedLock sl (resLock); statusText = s; }
    sendChangeMessage();
}

void AutoMasterProcessor::startAnalyze (bool fix)
{
    if (state.load() != 0 || capL.empty()) return;
    static const int secs[3] = { 8, 15, 30 };
    const int idx = juce::jlimit (0, 2, (int) *apvts.getRawParameterValue ("length"));
    const int target = juce::jmin ((int) (secs[idx] * sampleRate), (int) capL.size());
    fixRequested.store (fix); capPos.store (0); capTarget.store (target); capProgress.store (0.0f);
    setStatus (fix ? "Listening... play the loudest part of the track" : "Listening... play the track");
    state.store (1);
}

void AutoMasterProcessor::cancelAnalyze()
{
    if (state.load() == 1) { state.store (0); capProgress.store (0.0f); setStatus ("Analysis cancelled"); }
}

void AutoMasterProcessor::handleAsyncUpdate()
{
    if (state.load() != 2) return;
    state.store (3);
    pool.addJob ([this] { runAnalysis(); });
}

void AutoMasterProcessor::runAnalysis()
{
    const int n = capPos.load();
    const int profile = juce::jlimit (0, 2, (int) *apvts.getRawParameterValue ("profile"));
    const double target = *apvts.getRawParameterValue ("target");
    const double inten = *apvts.getRawParameterValue ("intensity") * 0.01;
    const bool fix = fixRequested.load();
    setStatus (fix ? "Analyzing and tuning the chain..." : "Analyzing...");

    if (fix)
    {
        auto plan = ama::planFix (capL.data(), capR.data(), n, sampleRate, profile, target, inten);
        if (plan.ok)
        {
            {
                const juce::ScopedLock sl (resLock);
                lastAnalysis = plan.before; hasAnalysis = true; changes = plan.log; lastProfile = profile;
                statusText = ama::fmt ("Done: predicted %.1f LUFS, %.1f dBTP", plan.predLufs, plan.predTruePeak);
            }
            {
                const juce::ScopedLock sl (slotLock);
                slots[activeSlot.load()] = plan.params;         // результат кладётся в активный слот (A или B)
            }
            setPendingParams (plan.params);
        }
        else setStatus (plan.error);
    }
    else
    {
        auto a = ama::analyse (capL.data(), capR.data(), n, sampleRate);
        {
            const juce::ScopedLock sl (resLock);
            if (a.valid) { lastAnalysis = a; hasAnalysis = true; lastProfile = profile; statusText = "Analysis done"; }
            else statusText = a.reason;
        }
    }
    capProgress.store (0.0f);
    state.store (0);
    sendChangeMessage();
}

void AutoMasterProcessor::setPendingParams (const ama::ChainParams& p)
{
    { juce::SpinLock::ScopedLockType l (paramLock); pending = p; }
    paramsDirty.store (true);
}

void AutoMasterProcessor::toggleAB()
{
    ama::ChainParams p;
    {
        const juce::ScopedLock sl (slotLock);
        activeSlot.store (1 - activeSlot.load());
        p = slots[activeSlot.load()];
    }
    setPendingParams (p);
    setStatus (activeSlot.load() == 0 ? "Slot A" : "Slot B  (compare at equal loudness - the fixed chain is louder)");
}

AutoMasterProcessor::Snapshot AutoMasterProcessor::getSnapshot()
{
    Snapshot s;
    { const juce::ScopedLock sl (resLock); s.analysis = lastAnalysis; s.hasAnalysis = hasAnalysis; s.changes = changes; s.status = statusText; s.profile = lastProfile; }
    s.slot = activeSlot.load();
    return s;
}

// ---------------------------------------------------------------- сохранение состояния
void AutoMasterProcessor::getStateInformation (juce::MemoryBlock& destData)
{
    auto state = apvts.copyState();
    {
        const juce::ScopedLock sl (slotLock);
        state.setProperty ("slotA", juce::String (slots[0].serialize()), nullptr);
        state.setProperty ("slotB", juce::String (slots[1].serialize()), nullptr);
        state.setProperty ("activeSlot", activeSlot.load(), nullptr);
    }
    {
        const juce::ScopedLock rl (resLock);
        juce::String ch; for (auto& c : changes) ch << juce::String (c) << "\n";
        state.setProperty ("changes", ch, nullptr);
    }
    if (auto xml = state.createXml())
        copyXmlToBinary (*xml, destData);
}

void AutoMasterProcessor::setStateInformation (const void* data, int sizeInBytes)
{
    auto xml = getXmlFromBinary (data, sizeInBytes);
    if (xml == nullptr || ! xml->hasTagName (apvts.state.getType())) return;
    auto tree = juce::ValueTree::fromXml (*xml);
    apvts.replaceState (tree);

    ama::ChainParams a, b;
    const bool okA = ama::ChainParams::deserialize (tree.getProperty ("slotA").toString().toStdString(), a);
    const bool okB = ama::ChainParams::deserialize (tree.getProperty ("slotB").toString().toStdString(), b);
    const int act = juce::jlimit (0, 1, (int) tree.getProperty ("activeSlot", 0));
    ama::ChainParams cur;
    {
        const juce::ScopedLock sl (slotLock);
        if (okA) slots[0] = a;
        if (okB) slots[1] = b;
        activeSlot.store (act); cur = slots[act];
    }
    {
        const juce::ScopedLock rl (resLock);
        changes.clear();
        juce::StringArray lines; lines.addLines (tree.getProperty ("changes").toString());
        for (auto& l : lines) if (l.isNotEmpty()) changes.push_back (l.toStdString());
        statusText = changes.empty() ? "Press Analyze & Fix while the track is playing" : "Settings restored from the project";
    }
    setPendingParams (cur);
    sendChangeMessage();
}

juce::AudioProcessorEditor* AutoMasterProcessor::createEditor() { return new AutoMasterEditor (*this); }

juce::AudioProcessor* JUCE_CALLTYPE createPluginFilter() { return new AutoMasterProcessor(); }
