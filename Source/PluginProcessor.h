#pragma once
#include <JuceHeader.h>
#include <atomic>
#include <string>
#include <vector>
#include "AmaCore.h"

// AutoMaster Assistant: анализатор + автонастройка цепочки Input gain -> AutoEQ -> Glue Comp -> Stereo -> Limiter.
class AutoMasterProcessor : public juce::AudioProcessor,
                            public juce::ChangeBroadcaster,
                            private juce::AsyncUpdater
{
public:
    AutoMasterProcessor();
    ~AutoMasterProcessor() override;

    void prepareToPlay (double sampleRate, int samplesPerBlock) override;
    void releaseResources() override {}
    bool isBusesLayoutSupported (const BusesLayout& layouts) const override;
    void processBlock (juce::AudioBuffer<float>&, juce::MidiBuffer&) override;

    juce::AudioProcessorEditor* createEditor() override;
    bool hasEditor() const override { return true; }

    const juce::String getName() const override { return "AutoMaster Assistant"; }
    bool acceptsMidi() const override { return false; }
    bool producesMidi() const override { return false; }
    bool isMidiEffect() const override { return false; }
    double getTailLengthSeconds() const override { return 0.0; }

    int getNumPrograms() override { return 1; }
    int getCurrentProgram() override { return 0; }
    void setCurrentProgram (int) override {}
    const juce::String getProgramName (int) override { return {}; }
    void changeProgramName (int, const juce::String&) override {}

    void getStateInformation (juce::MemoryBlock& destData) override;
    void setStateInformation (const void* data, int sizeInBytes) override;

    juce::AudioProcessorValueTreeState apvts;

    // ---- индикаторы (читает редактор)
    std::atomic<float> inLufs { -120.0f }, outLufs { -120.0f };   // моментальная громкость, LUFS
    std::atomic<float> tpPeak { 0.0f };                           // максимум true-peak с последнего чтения (линейный)
    std::atomic<float> capProgress { 0.0f };                      // 0..1 пока идёт запись для анализа
    std::atomic<int>   state { 0 };                               // 0 ожидание, 1 запись, 2/3 анализ

    // ---- действия (поток интерфейса)
    void startAnalyze (bool fix);       // запись N секунд входного звука -> анализ (и настройка, если fix)
    void cancelAnalyze();
    void toggleAB();

    struct Snapshot
    {
        ama::Analysis analysis; bool hasAnalysis = false;
        std::vector<std::string> changes; std::string status;
        int slot = 0, profile = 0;
    };
    Snapshot getSnapshot();

private:
    static juce::AudioProcessorValueTreeState::ParameterLayout createLayout();
    void handleAsyncUpdate() override;
    void runAnalysis();
    void setStatus (const std::string& s);
    void setPendingParams (const ama::ChainParams& p);
    void captureBlock (const float* l, const float* r, int n);

    // цепочка и индикаторы (аудио-поток)
    ama::Chain chain;
    ama::MomentaryMeter mIn, mOut;
    ama::TruePeakMeter tpL, tpR;
    ama::DelayLine dryL, dryR;                     // сухой сигнал с той же задержкой, что у цепочки (Bypass / Dry-Wet)
    std::vector<float> dryBufL, dryBufR;
    float wetAmt = 1.0f, wetCoef = 0.01f;
    double sampleRate = 44100.0; int maxBlock = 512;

    // новые параметры цепочки: поток интерфейса -> аудио-поток
    juce::SpinLock paramLock; ama::ChainParams pending; std::atomic<bool> paramsDirty { false };

    // слоты A/B
    juce::CriticalSection slotLock; ama::ChainParams slots[2]; std::atomic<int> activeSlot { 0 };

    // запись звука для анализа
    std::vector<float> capL, capR; std::atomic<int> capPos { 0 }, capTarget { 0 }; std::atomic<bool> fixRequested { false };

    // результаты
    juce::CriticalSection resLock; ama::Analysis lastAnalysis; bool hasAnalysis = false;
    std::vector<std::string> changes; std::string statusText { "Press Analyze & Fix while the track is playing" }; int lastProfile = 0;

    juce::ThreadPool pool { 1 };

    JUCE_DECLARE_NON_COPYABLE_WITH_LEAK_DETECTOR (AutoMasterProcessor)
};
