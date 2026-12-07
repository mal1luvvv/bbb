#pragma once
#include <JuceHeader.h>
#include "PluginProcessor.h"

namespace Theme
{
    const juce::Colour bg     { 0xff13131a };
    const juce::Colour panel  { 0xff1c1c26 };
    const juce::Colour panel2 { 0xff262633 };
    const juce::Colour stroke { 0xff3a3a4a };
    const juce::Colour text   { 0xffe9e9f0 };
    const juce::Colour dim    { 0xff8b8b9c };
    const juce::Colour accent { 0xfff2f2f7 };
    const juce::Colour orange { 0xfff0a030 };
}

// График: измеренный тональный баланс (белая линия) против цели профиля (оранжевая), по 1/3-октавным полосам
class SpectrumView : public juce::Component
{
public:
    void setData (const ama::Analysis* a, int profile);
    void paint (juce::Graphics&) override;
private:
    bool has = false; float meas[ama::kNumBands] {}, tgt[ama::kNumBands] {}; bool ok[ama::kNumBands] {};
};

class AutoMasterEditor : public juce::AudioProcessorEditor,
                         private juce::ChangeListener,
                         private juce::Timer
{
public:
    explicit AutoMasterEditor (AutoMasterProcessor&);
    ~AutoMasterEditor() override;

    void paint (juce::Graphics&) override;
    void resized() override;

private:
    void changeListenerCallback (juce::ChangeBroadcaster*) override { refresh(); }
    void timerCallback() override;
    void refresh();

    AutoMasterProcessor& proc;

    juce::ComboBox profileBox, lengthBox;
    juce::TextButton analyzeBtn { "Analyze" }, fixBtn { "Analyze & Fix" }, abBtn { "A" };
    juce::ToggleButton bypassBtn { "Bypass" };
    juce::Slider targetSl, intenSl, mixSl;
    juce::Label targetLbl, intenLbl, mixLbl, statusLbl, metricsLbl, changesTitle;
    juce::TextEditor changesBox;
    SpectrumView spectrum;

    std::unique_ptr<juce::AudioProcessorValueTreeState::ComboBoxAttachment> profileAtt, lengthAtt;
    std::unique_ptr<juce::AudioProcessorValueTreeState::SliderAttachment> targetAtt, intenAtt, mixAtt;
    std::unique_ptr<juce::AudioProcessorValueTreeState::ButtonAttachment> bypassAtt;

    float dispIn = -60.0f, dispOut = -60.0f, dispTp = -60.0f;    // показанные значения индикаторов, дБ
    juce::String lastChanges;

    JUCE_DECLARE_NON_COPYABLE_WITH_LEAK_DETECTOR (AutoMasterEditor)
};
