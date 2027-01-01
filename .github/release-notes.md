This release contains the command-line programs of move-r for Linux, Windows and macOS. You do not have to install any other software to use them.

**Which file to download**

- **Linux:** The files with `linux` in their name work on every x86-64 distribution.
- **Windows:** The files with `windows` in their name work on Windows 10 and later versions.
- **macOS:** The files with `darwin` in their name work on macOS 15 and later versions. Download the file with `arm64` for a Mac with Apple silicon and the file with `x86_64` for a Mac with an Intel processor. If macOS blocks a program after the download, run `xattr -d com.apple.quarantine <program>` in a terminal.
- **Source code:** The file with `source` in its name contains the source code of this release (commit @COMMIT@) and of all submodules. GitHub also adds the files `Source code (zip)` and `Source code (tar.gz)` to every release. These two files do not contain the submodules, so the programs cannot be built from them.

There are two versions for Linux and Windows. Download `x86-64-v3` if your processor supports AVX2. Most Intel processors since 2013 and most AMD processors since 2017 support it. Download `x86-64-v2` if your processor is older.

The folder `licenses/` in each package contains the licenses of the libraries that the programs use.
