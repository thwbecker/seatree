# SEATREE packaged builds

Scripts to build a self-contained AppImage (Linux) or an application
bundle and DMG (macOS) of the SEATREE GUI, written by Dunyu Liu.
Both expect the compiled codes to have been built first with
`make all` in the repository root.

## Quick Build

From root directory:
```bash
./build.sh              # Build seatree.exe (main)
./build.sh clean        # Clean all build artifacts
```

## Build Scripts

- `build-appimage-gtk.sh` - Main AppImage with GTK4 dependencies
- `build.seatree.on.macos.sh` - macOS application bundle and DMG
- `clean.sh` - Remove all generated files

The portable AppImage script mentioned in earlier versions is not in
the repository at the moment. The AppImage scripts expect HC and
ConMan to have been built with `make all` in the root directory.

The AppImage bundles GMT 6 from the build system: the `gmt`
executable with its libraries, the GMT share directory including the
GSHHG coastlines and DCW borders (about 100 MB), and the supplements
plugin. GMT 4 is no longer bundled. In December 2026, the AppImage was
built on Ubuntu 24.04 with GMT 6.5.0, and the HC module ran and
plotted with the bundled GMT while the system GMT was removed
(`test/gui_smoke_test.py hc` run with the AppImage's environment).
The other modules were not tested in the AppImage.

## Output

- `seatree.exe` - Main AppImage (works on modern Linux)

## Requirements

On the build system: GMT 6 with the coastline and border data
(`sudo apt-get install gmt gmt-gshhg gmt-dcw`) and the GTK 4
development files (`libgtk-4-dev`).

Build tools are downloaded automatically:
- linuxdeploy-x86_64.AppImage
- appimagetool-x86_64.AppImage
- linuxdeploy-plugin-gtk.sh

## Usage

Built AppImages are self-contained and require no installation:
```bash
./seatree.exe
```