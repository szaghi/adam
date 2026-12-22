| Site | Case | Nodes x ranks | Layout | Save, median (range) | Saves | Files per save | Bytes per save |
|---|---|---|---|---|---|---|---|
| SpaceHPC | couette | 1 x 64 | one file, aligned (NFS: lock off) | 1.56 s (1.31 to 2.08) | 12 | 1 | 11837 MB |
| SpaceHPC | couette | 1 x 64 | a file per rank | 0.123 s (0.106 to 0.141) | 12 | 64 | 603 MB |
| SpaceHPC | couette | 1 x 64 | one file, default MPI-IO (NFS: file lock) | 1.3 s (1.13 to 1.82) | 12 | 1 | 602 MB |
| SpaceHPC | couette | 4 x 64 | one file, aligned (NFS: lock off) | 4.06 s (3.19 to 4.37) | 12 | 1 | 11837 MB |
| SpaceHPC | couette | 4 x 64 | a file per rank | 0.0915 s (0.0825 to 0.304) | 12 | 256 | 604 MB |
| SpaceHPC | couette | 4 x 64 | one file, default MPI-IO (NFS: file lock) | 3.25 s (2.82 to 3.55) | 12 | 1 | 602 MB |
| SpaceHPC | sphere | 1 x 64 | one file, aligned (NFS: lock off) | 1.23 s (0.872 to 1.42) | 12 | 1 | 4320 MB |
| SpaceHPC | sphere | 1 x 64 | a file per rank | 0.104 s (0.0988 to 0.484) | 12 | 64 | 554 MB |
| SpaceHPC | sphere | 1 x 64 | one file, default MPI-IO (NFS: file lock) | 1.06 s (0.9 to 1.58) | 12 | 1 | 554 MB |
| SpaceHPC | sphere | 4 x 64 | one file, aligned (NFS: lock off) | 3.42 s (2.8 to 4.1) | 12 | 1 | 4320 MB |
| SpaceHPC | sphere | 4 x 64 | a file per rank | 0.177 s (0.0924 to 0.228) | 12 | 256 | 557 MB |
| SpaceHPC | sphere | 4 x 64 | one file, default MPI-IO (NFS: file lock) | 2.9 s (2.52 to 3.25) | 12 | 1 | 554 MB |
| medooza | couette | 1 x 64 | one file, aligned (NFS: lock off) | 4.67 s (4.31 to 190) | 12 | 1 | 625 MB |
| medooza | couette | 1 x 64 | a file per rank | 0.723 s (0.634 to 0.914) | 12 | 64 | 603 MB |
| medooza | couette | 1 x 64 | one file, default MPI-IO (NFS: file lock) | 188 s (156 to 250); 1 of 3 runs not finished | 10 | 1 | 602 MB |
| medooza | couette | 4 x 64 | one file, aligned (NFS: lock off) | 4.65 s (3.87 to 44.5); 2 of 2 runs not finished | 4 | - | - |
| medooza | couette | 4 x 64 | a file per rank | 0.759 s (0.632 to 0.817) | 12 | 256 | 604 MB |
| medooza | couette | 4 x 64 | one file, default MPI-IO (NFS: file lock) | not finished (1 of 1 runs) | 0 | - | - |
| medooza | sphere | 1 x 64 | one file, aligned (NFS: lock off) | 2.75 s (2.42 to 259) | 12 | 1 | 563 MB |
| medooza | sphere | 1 x 64 | a file per rank | 0.563 s (0.5 to 0.632) | 12 | 64 | 554 MB |
| medooza | sphere | 1 x 64 | one file, default MPI-IO (NFS: file lock) | 185 s (126 to 215); 2 of 3 runs not finished | 8 | 1 | 554 MB |
| medooza | sphere | 4 x 64 | one file, aligned (NFS: lock off) | 85.4 s (2.67 to 254); 3 of 3 runs not finished | 8 | - | - |
| medooza | sphere | 4 x 64 | a file per rank | 0.573 s (0.522 to 0.646) | 12 | 256 | 557 MB |
| medooza | sphere | 4 x 64 | one file, default MPI-IO (NFS: file lock) | not finished (1 of 1 runs) | 0 | - | - |
