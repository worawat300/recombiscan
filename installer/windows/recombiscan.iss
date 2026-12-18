; RecombiScan - Windows installer (per-user, no administrator rights needed)
; Build: ISCC /DAppVersion=0.4.0 installer\windows\recombiscan.iss
; Expects: dist\RecombiScan\ (PyInstaller one-folder app)
;          installer\windows\engine\recombiscan-engine.tar.gz

#ifndef AppVersion
  #define AppVersion "0.0.0"
#endif
#define EngineDistro "RecombiScan"

[Setup]
AppId={{7F2C4A18-6D93-4B52-9E07-2A8C1F5D9B64}
AppName=RecombiScan
AppVersion={#AppVersion}
AppPublisher=RecombiScan project
DefaultDirName={autopf}\RecombiScan
DefaultGroupName=RecombiScan
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
OutputDir=..\..\dist
OutputBaseFilename=RecombiScan-{#AppVersion}-Windows-x64-Setup
SetupIconFile=..\..\recombiscan\assets\icons\recombiscan.ico
Compression=lzma2/fast
SolidCompression=no
WizardStyle=modern
UninstallDisplayName=RecombiScan
UninstallDisplayIcon={app}\RecombiScan.exe

[Tasks]
Name: "desktopicon"; Description: "Create a desktop shortcut"; GroupDescription: "Shortcuts:"

[Files]
Source: "..\..\dist\RecombiScan\*"; DestDir: "{app}"; Flags: recursesubdirs createallsubdirs ignoreversion
Source: "engine\recombiscan-engine.tar.gz"; DestDir: "{app}\engine"; Flags: nocompression ignoreversion
Source: "..\..\THIRD_PARTY_NOTICES.md"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{autoprograms}\RecombiScan"; Filename: "{app}\RecombiScan.exe"
Name: "{autodesktop}\RecombiScan"; Filename: "{app}\RecombiScan.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\RecombiScan.exe"; Description: "Open RecombiScan"; Flags: postinstall nowait skipifsilent

[UninstallRun]
Filename: "{sys}\wsl.exe"; Parameters: "--unregister {#EngineDistro}"; Flags: runhidden; RunOnceId: "UnregisterEngine"

[UninstallDelete]
Type: filesandordirs; Name: "{localappdata}\RecombiScan\wsl"

[Code]
function WslReady(): Boolean;
var
  rc: Integer;
begin
  Result := FileExists(ExpandConstant('{sys}\wsl.exe')) and
            Exec(ExpandConstant('{sys}\wsl.exe'), '--status', '', SW_HIDE, ewWaitUntilTerminated, rc) and
            (rc = 0);
end;

procedure CurStepChanged(CurStep: TSetupStep);
var
  rc: Integer;
  dest: String;
begin
  if CurStep <> ssPostInstall then
    exit;
  if not WslReady() then
  begin
    SuppressibleMsgBox('RecombiScan is installed, but WSL (Windows Subsystem for Linux) is not '
      + 'enabled, so the engine that runs MAFFT and IQ-TREE could not be set up yet.' + #13#10#13#10
      + 'Ask your IT staff to run this once in an administrator terminal and restart the computer:'
      + #13#10#13#10 + '    wsl --install --no-distribution' + #13#10#13#10
      + 'Then reinstall RecombiScan.',
      mbInformation, MB_OK, IDOK);
    exit;
  end;
  WizardForm.StatusLabel.Caption := 'Setting up the RecombiScan engine (WSL) - this can take a few minutes...';
  dest := ExpandConstant('{localappdata}\RecombiScan\wsl');
  ForceDirectories(dest);
  { replace any engine from an earlier version; results live on the Windows side and are not touched }
  Exec(ExpandConstant('{sys}\wsl.exe'), '--unregister {#EngineDistro}', '', SW_HIDE, ewWaitUntilTerminated, rc);
  if not Exec(ExpandConstant('{sys}\wsl.exe'),
              '--import {#EngineDistro} "' + dest + '" "' + ExpandConstant('{app}\engine\recombiscan-engine.tar.gz') + '"',
              '', SW_HIDE, ewWaitUntilTerminated, rc) or (rc <> 0) then
    SuppressibleMsgBox('The RecombiScan engine could not be set up (code ' + IntToStr(rc) + '). '
      + 'Reinstalling usually fixes this. If it does not, check that WSL works by running '
      + '"wsl --status" in a terminal.',
      mbError, MB_OK, IDOK);
end;
