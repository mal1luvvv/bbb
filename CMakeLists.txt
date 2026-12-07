cmake_minimum_required(VERSION 3.22)
project(AutoMasterAssistant VERSION 1.0.0)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Копирование .vst3 в C:\Program Files\Common Files\VST3 требует прав администратора.
# ASSUMPTION: по умолчанию выключено (в CI нет прав), локально включается: -DAMA_COPY_VST3=ON
option(AMA_COPY_VST3 "Copy VST3 to the system VST3 folder after build" OFF)

include(FetchContent)
# JUCE 7.0.12 — последняя стабильная ветка 7.x (VERIFY: при желании можно поднять тег)
FetchContent_Declare(JUCE
    GIT_REPOSITORY https://github.com/juce-framework/JUCE.git
    GIT_TAG 7.0.12
    GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(JUCE)

# ---- автотесты DSP-ядра (чистый C++, без JUCE): LUFS, true-peak, спектр, EQ, компрессор, стерео, лимитер, Analyze&Fix
enable_testing()
add_executable(ama_tests tests/ama_tests.cpp)
target_compile_features(ama_tests PRIVATE cxx_std_17)
target_compile_options(ama_tests PRIVATE $<$<CXX_COMPILER_ID:MSVC>:/utf-8>)
add_test(NAME ama_tests COMMAND ama_tests)

juce_add_plugin(AutoMasterAssistant
    COMPANY_NAME "YourName"
    IS_SYNTH FALSE
    NEEDS_MIDI_INPUT FALSE
    NEEDS_MIDI_OUTPUT FALSE
    PLUGIN_MANUFACTURER_CODE Yrnm
    PLUGIN_CODE Amas
    FORMATS VST3 Standalone
    COPY_PLUGIN_AFTER_BUILD ${AMA_COPY_VST3}
    VST3_COPY_DIR "C:/Program Files/Common Files/VST3"
    PRODUCT_NAME "AutoMaster Assistant")

juce_generate_juce_header(AutoMasterAssistant)

target_sources(AutoMasterAssistant PRIVATE
    Source/PluginProcessor.cpp
    Source/PluginEditor.cpp)

target_compile_definitions(AutoMasterAssistant PUBLIC
    JUCE_WEB_BROWSER=0
    JUCE_USE_CURL=0
    JUCE_VST3_CAN_REPLACE_VST2=0)

target_compile_options(AutoMasterAssistant PRIVATE $<$<CXX_COMPILER_ID:MSVC>:/utf-8>)

# juce_dsp понадобится с Э3 (фильтры, компрессор, лимитер); подключаем сразу
target_link_libraries(AutoMasterAssistant
    PRIVATE
        juce::juce_audio_utils
        juce::juce_dsp
    PUBLIC
        juce::juce_recommended_config_flags)
