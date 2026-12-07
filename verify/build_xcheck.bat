@echo off
rem Build and run xcheck.exe: fft_q18 library vs the Bambu-tested C model.
setlocal
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul || exit /b 1
cd /d "%~dp0"
set B=%~dp0..\..\bambu_fft16k_q17
set L=%~dp0..\src
if not exist obj mkdir obj
cl /nologo /O2 /std:c11 /W3 /c /Foobj\ /I"%B%" /FI"%~dp0..\..\ors_fidelity\msvc_shim.h" "%B%\arm_cfft_radix4_q17.c" || exit /b 1
cl /nologo /O2 /std:c11 /W3 /c /Foobj\ /I"%B%" /I"%L%" xcheck.c "%L%\q18.c" "%L%\cq18.c" "%L%\twiddle_q18.c" "%L%\twiddle_q18_rom_table.c" "%L%\agu_r4_q18.c" "%L%\bfly_r4_q18.c" "%L%\bfp_q18.c" "%L%\bitrev_q18.c" "%L%\fft_q18.c" || exit /b 1
link /nologo /out:xcheck.exe obj\*.obj || exit /b 1
"%~dp0xcheck.exe"
