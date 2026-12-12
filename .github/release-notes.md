Ready to run builds of SolitonDynamic, the 1D nonlinear Schrödinger equation solver using the Iterative Power Series method. No compiler needed.

## Downloads

| System | File |
|---|---|
| macOS (Apple Silicon and Intel) | `SolitonDynamic-macos-universal.zip` |
| Windows (64 bit) | `SolitonDynamic-windows-x64.zip` |
| Linux (64 bit) | `SolitonDynamic-linux-x64.zip` |

## Run

Unzip, then run it from a terminal in the folder where you want the results (`./SolitonDynamic`, or `SolitonDynamic.exe` on Windows). It writes `density.dat`, `norm.dat`, the energy files and more next to where you ran it. See the [README](https://github.com/islambazlamit/SolitonDynamic#readme) for what each file holds.

On macOS, if the first run is blocked, run `xattr -d com.apple.quarantine SolitonDynamic` once.

## Changes in this build

* Fixed a crash on start: the arrays were one element too small for the loops that fill them. The math is unchanged.
* The grid size is now a compile time constant, so the code also builds with Microsoft's compiler.
