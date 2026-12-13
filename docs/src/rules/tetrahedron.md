# Tetrahedron Rules

Quality markers:
- `P`: positive weights
- `N`: some negative weights
- `I`: all quadrature points are strictly inside the reference element
- `B`: some quadrature points lie on the boundary
- `O`: some quadrature points lie outside the reference element

[Back to Database Overview](index.md)

| Degree | Points | Accuracy | Quality | Orbits | Original | Reference |
| ---: | ---: | ---: | :---: | :--- | :--- | :--- |
| 1 | 1 | `2.44e-77` | PI | `[1, 0, 0, 0, 0]` | [Str71](@cite) | [JS21](@cite) (refined in 256-bit BigFloat, stored with 64 digits) |
| 1 | 1 | `2.44e-77` | PI | `[1, 0, 0, 0, 0]` | [Str71](@cite) | [WV15](@cite) |
| 2 | 4 | `2.54e-32` | PI | `[0, 1, 0, 0, 0]` | [Str71](@cite) | [WV15](@cite) |
| 2 | 4 | `7.10e-65` | PI | `[0, 1, 0, 0, 0]` | [Str71](@cite) | [JS21](@cite) (refined in 256-bit BigFloat, stored with 64 digits) |
| 3 | 8 | `8.88e-32` | PI | `[0, 2, 0, 0, 0]` |  | [JS21](@cite) |
| 3 | 8 | `9.76e-64` | PI | `[0, 2, 0, 0, 0]` |  | [WV15](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 4 | 14 | `2.79e-32` | PI | `[0, 2, 1, 0, 0]` |  | [JS21](@cite) |
| 4 | 14 | `7.51e-32` | PI | `[0, 2, 1, 0, 0]` |  | [CCGV22](@cite) |
| 5 | 14 | `1.32e-63` | PI | `[0, 2, 1, 0, 0]` |  | [WV15](@cite) (refined in 256-bit BigFloat, stored with 64 digits) |
| 5 | 14 | `6.36e-32` | PI | `[0, 2, 1, 0, 0]` |  | [CCGV22](@cite) |
| 5 | 14 | `6.36e-32` | PI | `[0, 2, 1, 0, 0]` |  | [JS21](@cite) |
| 6 | 24 | `1.61e-31` | PI | `[0, 3, 0, 1, 0]` |  | [CCGV22](@cite) |
| 6 | 24 | `1.61e-31` | PI | `[0, 3, 0, 1, 0]` |  | [JS21](@cite) |
| 6 | 24 | `3.42e-63` | PI | `[0, 3, 0, 1, 0]` |  | [WV15](@cite) (refined in 256-bit BigFloat, stored with 64 digits) |
| 7 | 35 | `1.31e-30` | PI | `[1, 1, 1, 2, 0]` |  | [JS21](@cite) |
| 7 | 35 | `1.60e-30` | PI | `[1, 1, 1, 2, 0]` |  | [CCGV22](@cite) |
| 7 | 35 | `2.36e-62` | PI | `[1, 1, 1, 2, 0]` |  | [WV15](@cite) (refined in 256-bit BigFloat, stored with 64 digits) |
| 8 | 46 | `1.10e-30` | PI | `[0, 4, 1, 2, 0]` |  | [CCGV22](@cite) |
| 8 | 46 | `1.22e-30` | PI | `[0, 4, 1, 2, 0]` |  | [WV15](@cite) |
| 8 | 46 | `7.49e-62` | PI | `[0, 4, 1, 2, 0]` |  | [ZCL09](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 8 | 46 | `8.37e-31` | PI | `[0, 4, 1, 2, 0]` |  | [JS21](@cite) |
| 9 | 59 | `2.04e-30` | PI | `[1, 4, 1, 3, 0]` |  | [CCGV22](@cite) |
| 9 | 59 | `2.38e-30` | PI | `[1, 4, 1, 3, 0]` |  | [JS21](@cite) |
| 9 | 59 | `9.53e-62` | PI | `[1, 4, 1, 3, 0]` |  | [WV15](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 10 | 79 | `7.04e-61` | PI | `[1, 3, 1, 5, 0]` |  | [CCGV22](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 10 | 81 | `3.38e-29` | PI | `[1, 2, 0, 6, 0]` |  | [WV15](@cite) |
| 10 | 81 | `8.01e-30` | PI | `[1, 2, 2, 5, 0]` |  | [JS21](@cite) |
| 11 | 98 | `8.94e-61` | PI | `[0, 5, 1, 4, 1]` |  | [CCGV22](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 11 | 110 | `5.61e-29` | PI | `[0, 2, 3, 5, 1]` |  | [JS21](@cite) |
| 12 | 123 | `8.76e-60` | PI | `[1, 5, 1, 6, 1]` |  | [CCGV22](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 12 | 168 | `1.50e-28` | PI | `[0, 3, 2, 4, 4]` |  | [JS21](@cite) |
| 13 | 145 | `1.82e-59` | PI | `[1, 3, 2, 8, 1]` |  | [CCGV22](@cite) (refined in 256-bit BigFloat, stored with 64 digits) |
| 13 | 172 | `3.64e-28` | PI | `[0, 4, 2, 6, 3]` |  | [JS21](@cite) |
| 14 | 175 | `2.55e-59` | PI | `[1, 6, 1, 10, 1]` |  | [CCGV22](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 14 | 204 | `7.41e-28` | PI | `[0, 6, 4, 5, 4]` |  | [JS21](@cite) |
| 14 | 236 | `1.48e-16` | PI | `[0, 5, 0, 4, 7]` |  | [ZCL09](@cite) |
| 15 | 209 | `1.55e-58` | PI | `[1, 4, 2, 11, 2]` |  | [CCGV22](@cite) (refined in 256-bit BigFloat, stored with 64 digits) |
| 15 | 264 | `8.71e-28` | PI | `[0, 3, 2, 6, 7]` |  | [JS21](@cite) |
| 16 | 248 | `1.41e-57` | PI | `[0, 8, 2, 11, 3]` |  | [CCGV22](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 16 | 304 | `1.91e-26` | PI | `[0, 4, 2, 7, 8]` |  | [JS21](@cite) |
| 17 | 284 | `3.30e-57` | PI | `[0, 8, 2, 14, 3]` |  | [CCGV22](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 17 | 364 | `1.02e-26` | PI | `[0, 4, 4, 9, 9]` |  | [JS21](@cite) |
| 18 | 343 | `3.56e-56` | PI | `[1, 6, 1, 18, 4]` |  | [CCGV22](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 18 | 436 | `8.10e-26` | PI | `[0, 7, 8, 10, 10]` |  | [JS21](@cite) |
| 19 | 383 | `3.40e-56` | PI | `[1, 7, 3, 18, 5]` |  | [CCGV22](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 19 | 487 | `6.94e-25` | PI | `[1, 3, 1, 13, 13]` |  | [JS21](@cite) |
| 20 | 441 | `1.23e-55` | PI | `[1, 8, 4, 20, 6]` |  | [CCGV22](@cite) (refined in 512-bit BigFloat, stored with 64 digits) |
| 20 | 552 | `4.67e-24` | PI | `[0, 6, 2, 13, 15]` |  | [JS21](@cite) |
