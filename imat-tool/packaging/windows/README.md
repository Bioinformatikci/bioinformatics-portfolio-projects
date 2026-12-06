# Windows installer

`imat_tool-1.0.1-Setup.exe` is a per-user Windows 10/11 (64-bit) installer with Python 3.10 and all
packages bundled. The installer is too large for the repository (about 172 MB), so it is attached to the
[`imat-tool-v1.0.1` release](https://github.com/Bioinformatikci/bioinformatics-portfolio-projects/releases/tag/imat-tool-v1.0.1).

- [`HOW_TO_USE.txt`](HOW_TO_USE.txt): requirements, installation, solver and model choice, troubleshooting.
- [`TEST_REPORT.md`](TEST_REPORT.md): what was tested on Windows 11, results, and what is not verified.
- [`imat_tool-1.0.1-Setup.exe.sha256`](imat_tool-1.0.1-Setup.exe.sha256): checksum of the installer.
  Check it in PowerShell with `Get-FileHash .\imat_tool-1.0.1-Setup.exe -Algorithm SHA256`.

The installer is not code-signed, so Windows SmartScreen asks for confirmation ("More info" > "Run anyway").

The Windows build adds Windows-specific fixes and an optional custom SBML model on top of the Linux code
in this folder; see `TEST_REPORT.md` for details. `start.bat` is an older, untested folder-install
launcher and is not used by the installer.
