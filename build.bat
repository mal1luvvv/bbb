@echo off
REM Local build. Needs: Visual Studio 2022 (Desktop C++), CMake, Git.
REM Run as Administrator to copy the plugin to C:\Program Files\Common Files\VST3
cmake -B build -A x64 -DAMA_COPY_VST3=ON || goto :err
cmake --build build --config Release --target AutoMasterAssistant_VST3 AutoMasterAssistant_Standalone || goto :err
echo.
echo Done. VST3 copied to C:\Program Files\Common Files\VST3
echo Standalone: build\AutoMasterAssistant_artefacts\Release\Standalone\
pause
exit /b 0
:err
echo BUILD FAILED - send the text above to the developer.
pause
exit /b 1
