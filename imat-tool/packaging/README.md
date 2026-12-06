# Packaging (platform-specific build files)

The program code in the tool folder is shared by all platforms. Only the build files differ:

- `linux/appimage/`: Linux AppImage build (`build_appimage.sh`, `AppRun`, icon, `NOTES.md`).
  The folder zip is built by `tools/make_dist.py`; the Linux launchers `start.sh`, `start-cli.sh`
  and `install-desktop-shortcut.sh` live in the tool folder.
- `windows/`: Windows files (`start.bat`). Not supported yet; see `windows/README.md`.

Build outputs go to `dist/` (git-ignored). Released AppImages are attached to the
repository's GitHub Releases.
