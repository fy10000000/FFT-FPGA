"""Generate the Visual Studio 2022 solution/project for fft_q18_r4.

Usage: python tools/gen_vs_project.py   (run from the fft_q18_r4 folder)
Re-run after adding source files. Keeps the GUIDs already in the .sln.
"""
import os, re, uuid

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(root)

SRCS = ["src/q18.c", "src/cq18.c", "src/twiddle_q18.c", "src/twiddle_q18_rom_table.c",
        "src/agu_r4_q18.c", "src/bfly_r4_q18.c", "src/bfp_q18.c", "src/bitrev_q18.c",
        "src/fft_q18.c", "src/spectrum_mul_q18.c", "src/doppler_q18.c", "src/noncoh_q18.c", "test/ref_fft_double.c", "test/corner_q18.c", "test/gps_ca_code.c", "test/gal_e1b_code.c", "test/gps_corr_test.c", "test/corner_q18_vectors.c", "test/main.c"]
HDRS = ["src/q18.h", "src/cq18.h", "src/fft_q18_dir.h", "src/twiddle_q18.h", "src/agu_r4_q18.h",
        "src/bfly_r4_q18.h", "src/bfp_q18.h", "src/bitrev_q18.h", "src/fft_q18.h", "src/spectrum_mul_q18.h", "src/doppler_q18.h", "src/noncoh_q18.h",
        "test/ref_fft_double.h", "test/corner_q18.h", "test/gps_ca_code.h", "test/gal_e1b_code.h", "test/gps_corr_test.h"]
NONE = ["README.md", "rtl/twiddle_q18_rom.mem", "tools/gen_twiddle_rom.py", "tools/gen_vs_project.py", "tools/gen_corner_vectors.py", "rtl/corner_q18_vectors.txt"]
BS = chr(92)


def win(p):
    return p.replace("/", BS)


def guid():
    return str(uuid.uuid4()).upper()


proj_guid, sln_guid = guid(), guid()
if os.path.exists("fft_q18_r4.sln"):
    g = re.findall(r"\{([0-9A-F-]{36})\}", open("fft_q18_r4.sln", encoding="utf-8-sig").read())
    proj_guid, sln_guid = g[1], g[-1]


def cfg(c, dbg):
    opt = "Disabled" if dbg else "MaxSpeed"
    extra = "" if dbg else ("      <FunctionLevelLinking>true</FunctionLevelLinking>\n"
                            "      <IntrinsicFunctions>true</IntrinsicFunctions>\n")
    return f"""  <ItemDefinitionGroup Condition="'$(Configuration)|$(Platform)'=='{c}|x64'">
    <ClCompile>
      <WarningLevel>Level4</WarningLevel>
      <SDLCheck>true</SDLCheck>
      <ConformanceMode>true</ConformanceMode>
      <CompileAs>CompileAsC</CompileAs>
      <LanguageStandard_C>stdc11</LanguageStandard_C>
      <AdditionalIncludeDirectories>$(ProjectDir)src;$(ProjectDir)test;%(AdditionalIncludeDirectories)</AdditionalIncludeDirectories>
      <PreprocessorDefinitions></PreprocessorDefinitions>
      <Optimization>{opt}</Optimization>
{extra}    </ClCompile>
    <Link>
      <SubSystem>Console</SubSystem>
      <GenerateDebugInformation>true</GenerateDebugInformation>
    </Link>
  </ItemDefinitionGroup>
"""


def items(tag, files, filt=None):
    out = ""
    for f in files:
        if filt:
            out += f'    <{tag} Include="{win(f)}">\n      <Filter>{filt(f)}</Filter>\n    </{tag}>\n'
        else:
            out += f'    <{tag} Include="{win(f)}" />\n'
    return out


def confgroup(c, dbg):
    wpo = "" if dbg else "    <WholeProgramOptimization>true</WholeProgramOptimization>\n"
    return f"""  <PropertyGroup Condition="'$(Configuration)|$(Platform)'=='{c}|x64'" Label="Configuration">
    <ConfigurationType>Application</ConfigurationType>
    <UseDebugLibraries>{'true' if dbg else 'false'}</UseDebugLibraries>
    <PlatformToolset>v143</PlatformToolset>
{wpo}    <CharacterSet>NotSet</CharacterSet>
  </PropertyGroup>
"""


proj = f"""<?xml version="1.0" encoding="utf-8"?>
<Project DefaultTargets="Build" xmlns="http://schemas.microsoft.com/developer/msbuild/2003">
  <ItemGroup Label="ProjectConfigurations">
    <ProjectConfiguration Include="Debug|x64">
      <Configuration>Debug</Configuration>
      <Platform>x64</Platform>
    </ProjectConfiguration>
    <ProjectConfiguration Include="Release|x64">
      <Configuration>Release</Configuration>
      <Platform>x64</Platform>
    </ProjectConfiguration>
  </ItemGroup>
  <PropertyGroup Label="Globals">
    <VCProjectVersion>17.0</VCProjectVersion>
    <Keyword>Win32Proj</Keyword>
    <ProjectGuid>{{{proj_guid}}}</ProjectGuid>
    <RootNamespace>fft_q18_r4</RootNamespace>
    <WindowsTargetPlatformVersion>10.0</WindowsTargetPlatformVersion>
  </PropertyGroup>
  <Import Project="$(VCTargetsPath){BS}Microsoft.Cpp.Default.props" />
{confgroup('Debug', True)}{confgroup('Release', False)}  <Import Project="$(VCTargetsPath){BS}Microsoft.Cpp.props" />
  <ImportGroup Label="PropertySheets">
    <Import Project="$(UserRootDir){BS}Microsoft.Cpp.$(Platform).user.props" Condition="exists('$(UserRootDir){BS}Microsoft.Cpp.$(Platform).user.props')" Label="LocalAppDataPlatform" />
  </ImportGroup>
  <PropertyGroup>
    <OutDir>$(ProjectDir)bin{BS}$(Configuration){BS}</OutDir>
    <IntDir>$(ProjectDir)obj{BS}$(Configuration){BS}</IntDir>
  </PropertyGroup>
{cfg('Debug', True)}{cfg('Release', False)}  <ItemGroup>
{items('ClCompile', SRCS)}  </ItemGroup>
  <ItemGroup>
{items('ClInclude', HDRS)}  </ItemGroup>
  <ItemGroup>
{items('None', NONE)}  </ItemGroup>
  <Import Project="$(VCTargetsPath){BS}Microsoft.Cpp.targets" />
</Project>
"""
open("fft_q18_r4.vcxproj", "w", newline="\r\n", encoding="utf-8").write(proj)


def filt(f):
    if f.startswith("src/"):
        return "Library"
    if f.startswith("test/"):
        return "Test"
    return "Docs and tools"


filters = f"""<?xml version="1.0" encoding="utf-8"?>
<Project ToolsVersion="4.0" xmlns="http://schemas.microsoft.com/developer/msbuild/2003">
  <ItemGroup>
    <Filter Include="Library">
      <UniqueIdentifier>{{{guid()}}}</UniqueIdentifier>
    </Filter>
    <Filter Include="Test">
      <UniqueIdentifier>{{{guid()}}}</UniqueIdentifier>
    </Filter>
    <Filter Include="Docs and tools">
      <UniqueIdentifier>{{{guid()}}}</UniqueIdentifier>
    </Filter>
  </ItemGroup>
  <ItemGroup>
{items('ClCompile', SRCS, filt)}  </ItemGroup>
  <ItemGroup>
{items('ClInclude', HDRS, filt)}  </ItemGroup>
  <ItemGroup>
{items('None', NONE, filt)}  </ItemGroup>
</Project>
"""
open("fft_q18_r4.vcxproj.filters", "w", newline="\r\n", encoding="utf-8").write(filters)

sln = f"""
Microsoft Visual Studio Solution File, Format Version 12.00
# Visual Studio Version 17
VisualStudioVersion = 17.0.31903.59
MinimumVisualStudioVersion = 10.0.40219.1
Project("{{8BC9CEB8-8B4A-11D0-8D11-00A0C91BC942}}") = "fft_q18_r4", "fft_q18_r4.vcxproj", "{{{proj_guid}}}"
EndProject
Global
	GlobalSection(SolutionConfigurationPlatforms) = preSolution
		Debug|x64 = Debug|x64
		Release|x64 = Release|x64
	EndGlobalSection
	GlobalSection(ProjectConfigurationPlatforms) = postSolution
		{{{proj_guid}}}.Debug|x64.ActiveCfg = Debug|x64
		{{{proj_guid}}}.Debug|x64.Build.0 = Debug|x64
		{{{proj_guid}}}.Release|x64.ActiveCfg = Release|x64
		{{{proj_guid}}}.Release|x64.Build.0 = Release|x64
	EndGlobalSection
	GlobalSection(SolutionProperties) = preSolution
		HideSolutionNode = FALSE
	EndGlobalSection
	GlobalSection(ExtensibilityGlobals) = postSolution
		SolutionGuid = {{{sln_guid}}}
	EndGlobalSection
EndGlobal
"""
open("fft_q18_r4.sln", "w", newline="\r\n", encoding="utf-8-sig").write(sln)
print("project", proj_guid, "solution", sln_guid)
