#include "PluginEditor.h"

// ------------------------------------------------------------ график тонального баланса
void SpectrumView::setData (const ama::Analysis* a, int profile)
{
    has = a != nullptr && a->valid;
    if (has)
    {
        ama::profileTargetRel (profile, tgt);
        for (int b = 0; b < ama::kNumBands; ++b) { meas[b] = a->bandRel[b]; ok[b] = a->bandOk[b]; }
    }
    repaint();
}

void SpectrumView::paint (juce::Graphics& g)
{
    auto r = getLocalBounds().toFloat();
    g.setColour (Theme::panel); g.fillRoundedRectangle (r, 8.0f);
    g.setColour (Theme::stroke); g.drawRoundedRectangle (r.reduced (0.5f), 8.0f, 1.0f);

    const float x0 = 10.0f, x1 = r.getWidth() - 10.0f, y0 = 22.0f, y1 = r.getHeight() - 20.0f;
    const int bFirst = 5, bLast = 29;                                     // 31.5 Гц ... 16 кГц
    auto xOf = [&] (int b) { return x0 + (x1 - x0) * (float) (b - bFirst) / (float) (bLast - bFirst); };
    auto yOf = [&] (float db) { return y1 - (y1 - y0) * (juce::jlimit (-18.0f, 12.0f, db) + 18.0f) / 30.0f; };

    g.setFont (juce::Font (11.0f)); g.setColour (Theme::dim);
    g.drawText ("tonal balance: measured vs profile target", 10, 3, (int) r.getWidth() - 20, 14, juce::Justification::centredLeft);
    for (float db : { -12.0f, -6.0f, 0.0f, 6.0f }) { g.setColour (Theme::stroke); g.drawHorizontalLine ((int) yOf (db), x0, x1); }
    const std::pair<int, const char*> marks[] = { { 8, "63" }, { 11, "125" }, { 14, "250" }, { 17, "1k" }, { 20, "2k" }, { 23, "4k" }, { 26, "8k" }, { 29, "16k" } };
    g.setColour (Theme::dim);
    for (auto& m : marks) g.drawText (m.second, (int) xOf (m.first) - 14, (int) r.getHeight() - 16, 28, 12, juce::Justification::centred);

    if (! has) { g.setColour (Theme::dim); g.setFont (juce::Font (13.0f)); g.drawText ("run Analyze to see the tonal balance", getLocalBounds(), juce::Justification::centred); return; }

    juce::Path pt, pm; bool f1 = true, f2 = true;
    for (int b = bFirst; b <= bLast; ++b)
    {
        const float x = xOf (b);
        if (f1) { pt.startNewSubPath (x, yOf (tgt[b])); f1 = false; } else pt.lineTo (x, yOf (tgt[b]));
        if (ok[b]) { if (f2) { pm.startNewSubPath (x, yOf (meas[b])); f2 = false; } else pm.lineTo (x, yOf (meas[b])); }
    }
    g.setColour (Theme::orange); g.strokePath (pt, juce::PathStrokeType (2.0f));
    g.setColour (Theme::text);   g.strokePath (pm, juce::PathStrokeType (2.0f));
}

// ------------------------------------------------------------ редактор
static void styleLabel (juce::Label& l, float size, juce::Colour c, juce::Justification j = juce::Justification::centredLeft)
{
    l.setFont (juce::Font (size)); l.setColour (juce::Label::textColourId, c); l.setJustificationType (j);
}

AutoMasterEditor::AutoMasterEditor (AutoMasterProcessor& p) : AudioProcessorEditor (&p), proc (p)
{
    setSize (780, 600);

    profileBox.addItem ("Modern Pop", 1); profileBox.addItem ("EDM", 2); profileBox.addItem ("Hip-Hop", 3);
    lengthBox.addItem ("8 s", 1); lengthBox.addItem ("15 s", 2); lengthBox.addItem ("30 s", 3);
    for (auto* c : { &profileBox, &lengthBox })
    {
        c->setColour (juce::ComboBox::backgroundColourId, Theme::panel2);
        c->setColour (juce::ComboBox::textColourId, Theme::text);
        c->setColour (juce::ComboBox::outlineColourId, Theme::stroke);
        c->setColour (juce::ComboBox::arrowColourId, Theme::text);
        addAndMakeVisible (c);
    }
    profileAtt = std::make_unique<juce::AudioProcessorValueTreeState::ComboBoxAttachment> (proc.apvts, "profile", profileBox);
    lengthAtt  = std::make_unique<juce::AudioProcessorValueTreeState::ComboBoxAttachment> (proc.apvts, "length", lengthBox);

    for (auto* b : { &analyzeBtn, &fixBtn, &abBtn })
    {
        b->setColour (juce::TextButton::buttonColourId, Theme::panel2);
        b->setColour (juce::TextButton::textColourOffId, Theme::text);
        addAndMakeVisible (b);
    }
    fixBtn.setColour (juce::TextButton::buttonColourId, Theme::accent);
    fixBtn.setColour (juce::TextButton::textColourOffId, Theme::bg);
    analyzeBtn.onClick = [this] { if (proc.state.load() == 1) proc.cancelAnalyze(); else proc.startAnalyze (false); };
    fixBtn.onClick     = [this] { if (proc.state.load() == 1) proc.cancelAnalyze(); else proc.startAnalyze (true); };
    abBtn.onClick      = [this] { proc.toggleAB(); };

    bypassBtn.setColour (juce::ToggleButton::textColourId, Theme::text);
    bypassBtn.setColour (juce::ToggleButton::tickColourId, Theme::accent);
    addAndMakeVisible (bypassBtn);
    bypassAtt = std::make_unique<juce::AudioProcessorValueTreeState::ButtonAttachment> (proc.apvts, "bypass", bypassBtn);

    struct S { juce::Slider* s; const char* id; const char* suffix; };
    for (auto& d : { S { &targetSl, "target", " LUFS" }, S { &intenSl, "intensity", " %" }, S { &mixSl, "mix", " %" } })
    {
        d.s->setSliderStyle (juce::Slider::LinearHorizontal);
        d.s->setTextBoxStyle (juce::Slider::TextBoxRight, false, 80, 20);
        d.s->setTextValueSuffix (d.suffix);
        d.s->setColour (juce::Slider::trackColourId, Theme::accent);
        d.s->setColour (juce::Slider::thumbColourId, Theme::accent);
        d.s->setColour (juce::Slider::backgroundColourId, Theme::stroke);
        d.s->setColour (juce::Slider::textBoxTextColourId, Theme::text);
        d.s->setColour (juce::Slider::textBoxOutlineColourId, Theme::stroke);
        addAndMakeVisible (d.s);
    }
    targetSl.setNumDecimalPlacesToDisplay (1);
    targetAtt = std::make_unique<juce::AudioProcessorValueTreeState::SliderAttachment> (proc.apvts, "target", targetSl);
    intenAtt  = std::make_unique<juce::AudioProcessorValueTreeState::SliderAttachment> (proc.apvts, "intensity", intenSl);
    mixAtt    = std::make_unique<juce::AudioProcessorValueTreeState::SliderAttachment> (proc.apvts, "mix", mixSl);

    targetLbl.setText ("Target LUFS", juce::dontSendNotification);
    intenLbl.setText ("Intensity", juce::dontSendNotification);
    mixLbl.setText ("Mix (Dry/Wet)", juce::dontSendNotification);
    for (auto* l : { &targetLbl, &intenLbl, &mixLbl }) { styleLabel (*l, 13.0f, Theme::dim); addAndMakeVisible (l); }
    styleLabel (statusLbl, 13.0f, Theme::text); addAndMakeVisible (statusLbl);
    styleLabel (metricsLbl, 13.0f, Theme::text); addAndMakeVisible (metricsLbl);
    changesTitle.setText ("Applied changes", juce::dontSendNotification);
    styleLabel (changesTitle, 13.0f, Theme::dim); addAndMakeVisible (changesTitle);

    changesBox.setMultiLine (true, false);
    changesBox.setReadOnly (true);
    changesBox.setScrollbarsShown (true);
    changesBox.setFont (juce::Font (juce::Font::getDefaultMonospacedFontName(), 13.0f, juce::Font::plain));
    changesBox.setColour (juce::TextEditor::backgroundColourId, Theme::panel);
    changesBox.setColour (juce::TextEditor::textColourId, Theme::text);
    changesBox.setColour (juce::TextEditor::outlineColourId, Theme::stroke);
    addAndMakeVisible (changesBox);
    addAndMakeVisible (spectrum);

    proc.addChangeListener (this);
    startTimerHz (20);
    refresh();
}

AutoMasterEditor::~AutoMasterEditor() { proc.removeChangeListener (this); }

void AutoMasterEditor::resized()
{
    profileBox.setBounds (20, 56, 150, 30);
    lengthBox.setBounds (180, 56, 80, 30);
    analyzeBtn.setBounds (272, 56, 110, 30);
    fixBtn.setBounds (392, 56, 150, 30);
    bypassBtn.setBounds (620, 56, 90, 30);
    abBtn.setBounds (718, 56, 42, 30);
    statusLbl.setBounds (20, 92, 740, 20);

    targetLbl.setBounds (20, 128, 110, 24);   targetSl.setBounds (130, 128, 280, 24);
    intenLbl.setBounds (20, 158, 110, 24);    intenSl.setBounds (130, 158, 280, 24);
    mixLbl.setBounds (20, 188, 110, 24);      mixSl.setBounds (130, 188, 280, 24);

    spectrum.setBounds (20, 228, 440, 170);
    metricsLbl.setBounds (480, 228, 280, 170);
    changesTitle.setBounds (20, 406, 300, 20);
    changesBox.setBounds (20, 428, 740, 150);
}

void AutoMasterEditor::paint (juce::Graphics& g)
{
    g.fillAll (Theme::bg);
    g.setColour (Theme::text); g.setFont (juce::Font (22.0f, juce::Font::bold));
    g.drawText ("AutoMaster Assistant", 20, 12, 400, 30, juce::Justification::centredLeft);

    // прогресс записи
    const float prog = proc.state.load() == 1 ? proc.capProgress.load() : 0.0f;
    g.setColour (Theme::panel2); g.fillRoundedRectangle (20.0f, 116.0f, 740.0f, 5.0f, 2.5f);
    if (prog > 0.0f) { g.setColour (Theme::orange); g.fillRoundedRectangle (20.0f, 116.0f, 740.0f * prog, 5.0f, 2.5f); }

    // индикаторы справа от ползунков: LUFS in / LUFS out / true-peak
    auto bar = [&] (int y, const juce::String& name, float db, bool isPeak)
    {
        const juce::Rectangle<float> r (540.0f, (float) y, 140.0f, 14.0f);
        g.setColour (Theme::panel); g.fillRoundedRectangle (r, 4.0f);
        const float frac = juce::jlimit (0.0f, 1.0f, (db + 40.0f) / 40.0f);
        g.setColour (isPeak && db > -1.0f ? juce::Colours::red : Theme::accent);
        g.fillRoundedRectangle (r.withWidth (r.getWidth() * frac), 4.0f);
        g.setColour (Theme::dim); g.setFont (juce::Font (12.0f));
        g.drawText (name, 430, y - 2, 106, 18, juce::Justification::centredRight);
        g.setColour (Theme::text);
        g.drawText (db <= -99.0f ? juce::String ("-inf") : juce::String (db, 1), 686, y - 2, 74, 18, juce::Justification::centredLeft);
    };
    bar (131, "LUFS in", dispIn, false);
    bar (161, "LUFS out", dispOut, false);
    bar (191, "True peak dBTP", dispTp, true);
}

void AutoMasterEditor::timerCallback()
{
    auto fall = [] (float shown, float v) { return v > shown ? v : juce::jmax (v, shown - 1.0f); };
    dispIn  = fall (dispIn,  juce::jmax (-100.0f, proc.inLufs.load()));
    dispOut = fall (dispOut, juce::jmax (-100.0f, proc.outLufs.load()));
    const float tp = proc.tpPeak.exchange (0.0f);
    dispTp = fall (dispTp, (float) ama::linToDb (tp));

    const int st = proc.state.load();
    analyzeBtn.setButtonText (st == 1 ? "Cancel" : "Analyze");
    fixBtn.setButtonText (st == 1 ? "Cancel" : "Analyze & Fix");
    analyzeBtn.setEnabled (st == 0 || st == 1);
    fixBtn.setEnabled (st == 0 || st == 1);
    repaint (20, 116, 740, 5);
    repaint (430, 128, 330, 90);
}

void AutoMasterEditor::refresh()
{
    auto s = proc.getSnapshot();
    statusLbl.setText (juce::String (s.status), juce::dontSendNotification);
    abBtn.setButtonText (s.slot == 0 ? "A" : "B");

    spectrum.setData (s.hasAnalysis ? &s.analysis : nullptr, s.profile);

    juce::String m;
    if (s.hasAnalysis)
    {
        const auto& a = s.analysis;
        m << "Analysis of the input signal\n\n"
          << "Integrated loudness:  " << juce::String (a.lufs, 1) << " LUFS\n"
          << "True peak:            " << juce::String (a.truePeakDb, 1) << " dBTP\n"
          << "Crest factor:         " << juce::String (a.crestDb, 1) << " dB\n"
          << "Stereo correlation:   " << juce::String (a.correlation, 2) << "\n"
          << "Stereo width (S/M+S): " << juce::String (a.width, 2);
    }
    else m = "Analysis of the input signal\n\nPlay the track and press Analyze\nor Analyze & Fix.";
    metricsLbl.setText (m, juce::dontSendNotification);
    metricsLbl.setJustificationType (juce::Justification::topLeft);

    juce::String ch;
    for (auto& c : s.changes) ch << juce::String (c) << "\n";
    if (ch != lastChanges) { lastChanges = ch; changesBox.setText (ch.isEmpty() ? "(nothing applied yet)" : ch, false); }
}
