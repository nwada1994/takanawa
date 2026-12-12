# Changes by version

The text under a version goes into the notes of its GitHub release (scripts/dev/release_notes.py).

## 0.2.0

**Faster.** The structure factors, their derivatives and the normal equations are now made in one pass over the reflections by takanawa's own C++ code, in threads on every system. On the author's Mac (Apple M1, 8 threads), wall time in seconds; SHELXL 2025/1 runs there in a virtual machine, whose start (about 1 s) is included:

| Structure | Parameters | Reflections | L.S. | 0.1.0 | 0.2.0 | SHELXL |
|---|---:|---:|---:|---:|---:|---:|
| COD 2243923 | 67 | 1051 | 10 | 0.8 | 0.5 | 1.1 |
| COD 2244034 | 344 | 4420 | 20 | 2.5 | 1.1 | 1.5 |
| COD 2023249 | 515 | 7726 | 20 | 3.7 | 1.8 | 2.0 |
| CCDC 2333601 (crystalline sponge) | 1529 | 30485 | 10 | 19 | 8.6 | 11 |
| CCDC 2506278 | 2442 | 89240 | 10 | 74 | 39 | 64 |

Twins, HKLF 5, EXTI, SWAT and ABIN use the same code. The results are those of 0.1.0; the small differences that the `.lst` had between values of `-t` (signed zeros, the atom named after convergence) are gone on the five structures checked (macOS).

**Accepted now**

- Atom lines as SHELXT writes them, with the peak height after Uiso.
