# Memory

The Python package and the Rust library keep the tapes in memory, up to 512 MB
for the process. Tapes that go over this limit move to hidden temporary files.
You can change the limit:

```python
import rustjoy

rustjoy.set_max_memory("50 MB")  # use less memory
rustjoy.set_max_memory(None)     # no limit: never write temporary files
```

In Rust: `rustjoy::tape::set_max_memory(Some(50_000_000))`.

* The limit is for all the tapes of the process. A tape that goes over it moves
  to a hidden temporary file. Tapes that are in memory already stay there.
* The results are the same, byte for byte.
* There is nothing to clean up. On Linux and macOS the file has no name after it
  is made, and the system frees it when nothing uses the tape any more, also
  after a crash. On Windows the system deletes it.
* The files are in the directory for temporary files. Set `TMPDIR` (Linux and
  macOS) to use another one. On some Linux systems `/tmp` is in memory: then
  choose a directory on a disk. If no file can be made there, the tapes stay in
  memory.

The limit does not include:

* the work arrays of the modules, and Python itself;
* the PREPRO operations while they run: they have their data in memory;
* data that you ask for in memory, for example `to_bytes()`. `to_file()` needs
  little memory.

The `rustjoy` command does not need this: it always has its tapes in files.
