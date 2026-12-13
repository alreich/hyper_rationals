# Changelog

All notable changes to `hyprat` are listed here, newest first.  The format
follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Changed

- Removed support for Python 3.9
- **Breaking:** the imaginary units of rank 4 and up (sedenions, ...) are now
  written `u1, u2, ..., u15, ...` instead of `e1, e2, ..., e15, ...`, in `str()`,
  `repr`-style text, `Hy.parse` and `.latex()` (`u_{15}`), and the old `e<n>`
  labels are no longer accepted when reading text.  `e` looked like an exponent,
  and text such as `1e3` was read as `1*e3` rather than 1000.  Text with an
  `e<n>` label now raises `ValueError` in `Hy.parse` (`e5`, `1+e3`, ...); to
  update stored text, replace `e<n>` by `u<n>` (ranks 1 to 3 are unchanged).
  The notebooks and the README use the new labels
- Text operands in arithmetic and comparison are now read at the rank of the
  other operand (and in its algebra), so `'j'` is the quaternion `j` when the
  other operand is a quaternion: `Hy.parse('j', rank=2) + 'j'` is `(2j)`, where
  it was `(i+j)` because the text was read as the rank-1 unit.  Text that needs
  more units than the other operand's rank provides is still read at the higher
  rank, and nothing that worked before now fails.  Text next to a complex number
  (rank 1) is read as before
- `Hy.parse` (and so `Hy('...')`, `Hy.from_string` and text operands such as
  `x + '1+2j'`) is now strict about white space and signs, and raises
  `ValueError` for malformed text that it used to accept silently.  White space
  is allowed only at the ends, just inside the outer parentheses, and around
  `+` and `-`; inside a number (so also around `/`) or between a coefficient and
  its unit it is an error, so `'1 2'` (it was `12`), `'1 / 2'` (it was `1/2`),
  `'3 j'` (it was `3j`) and `'k L'` (it was `kL`) are rejected.  This is the
  same rule that `Hu.parse` has always had.  Every `+` or `-` must be followed by a number or a unit,
  so `'1+'`, `'+'`, `'--1'`, `'1++2j'` and `'1+-2j'` are rejected.  Everything
  that `str()` produces, and spacing such as `'( 1 + 2j )'` or `'1/2 + j'`,
  parses exactly as before.
- `Hy.parse(text, signs=...)` with more signs than the rank the text implies is no
  longer an error: the number of signs is the rank, and the text is read at that
  rank, so `Hy.parse('1+2j', signs=(-1, 1))` is now the quaternion `1+2j` (it
  raised `ValueError`).  A `signs=` that is too short for the text still raises
  `ValueError`, and so do all calls that worked before: their result is unchanged
- Reorganized the Jupyter notebooks for Read the Docs into three notebooks:
  `classic_hy`, `split_hy_and_interop` and `hurwitz_and_examples`
- `notebooks/hurwitz_and_examples.ipynb`: the two cryptography examples were
  rewritten. The factorization example now compares factors up to unit
  migration and no longer claims that factoring is hard; the key-exchange
  example now shows the attack that breaks it.

### Fixed

- Documented that `Hy.parse('5/0')` (and `Hy('5/0')`, `Hy(1, '5/0')` and text
  operands) raises `ZeroDivisionError`, as `fractions.Fraction('5/0')` does, rather
  than `ValueError`; `Hu.parse` raises `ValueError`.  Behavior is unchanged

- `Hy` values can now be pickled and unpickled, copied and deep-copied: `pickle.loads(pickle.dumps(x))`, `copy.copy(x)` and `copy.deepcopy(x)` raised
  `AttributeError` (`Hy instances are immutable`) because the default protocol sets attributes

### Added

- `Hu.parse` (and `Hu('...')`) accepts exponent notation in coefficients, as
  `Hy.parse` does: `'1e3'` is 1000 and `'2e1i'` is `20i`, and a result that is not a
  Hurwitz integer, such as `'1e-3'`, raises `ValueError`.  White space inside an
  exponent (`'1e - 3'`) is an error.  Text without exponents is read as before

- `Hy.parse` accepts exponent notation in coefficients, as `Hy('1e3')` and
  text operands (`x + '1e3'`) already did through `Fraction`: `'1e3'` is 1000,
  `'1.5E-3'` is 3/2000 and `'2e+1j'` is `20j`.  An exponent is `e` or `E`, an
  optional sign and digits after an integer or a decimal, with no white space in
  it (`'1e - 3'` is an error), and it is not available for fractions
  (`'1/2e3'` is an error).  `Hy.parse`, `Hy(...)` and text operands now agree.
  Numbers that `Hy.parse` accepted before are read as before

- `Hy.parse(..., rank=)` (also `Hy.from_string`), and `signs=` now fixes the rank
  of the text: `Hy.parse(str(x), signs=x.signs) == x` and
  `Hy.parse(str(x), rank=x.rank, signs=x.signs) == x` hold for every `x`.  The
  text printed for a `Hy` does not always determine its rank: `j` is the only
  unit at rank 1 but the second unit at rank 2 and up, so the quaternion `j`
  prints as `(j)`, which `Hy.parse` reads (as before, with neither `signs=` nor
  `rank=`) as the complex unit.  With `rank=`, or with `signs=` whose length is
  the rank, as for `Hy.units`, `Hy.random` and `Hy.from_array`, the text's units
  are those of that rank and it is padded with zeros up to it; a unit that does
  not exist at that rank is a `ValueError`.  If both are given, their lengths
  must agree.
  `notebooks/classic_hy.ipynb`: new section "Reading Text at a Given Rank", and
  the sentence that called `Hy.parse` the exact inverse of `str` now says it
  has this one caveat.
- `Hu.from_array()`, `Hu.to_array()` and `Hu.to_int_array()`: conversion to and
  from a flat list of the four coordinates, matching `Hy.from_array()` /
  `Hy.to_array()` (`to_int_array()` is defined for Lipschitz integers only).
- `notebooks/hurwitz_and_examples.ipynb`: new examples on exact 3D rotations,
  the binary tetrahedral group (with an optional check against `finalg`), sums
  of four squares, and Hurwitz division and the Euclidean algorithm.

## [0.2.0] - 2026-10-11

### Added

- **Hurwitz integers.**  New module `hyprat.hurwitz` with the immutable,
  integer-backed class `Hu` (stores doubled coordinates, so every value is
  an exact Python `int` computation):
  - construction, parsing, `from_hy` / `to_hy`, arithmetic, conjugate,
    norm, trace, and the 24 units (`Hu.units()`);
  - division with remainder (`divmod_left`, `divmod_right`), exact division,
    left/right divisibility and associates, canonical associates;
  - greatest common left/right divisors (`gcld`, `gcrd`) and the extended
    versions (`xgcld`, `xgcrd`);
  - primes, content and primitive part, and Conway-Smith factorization
    (`Hu.factor()` returning a `HuFactorization`);
  - enumeration of elements of a given norm (`of_norm`, `count_of_norm`,
    `primes_of_norm`) and Lagrange's four-square theorem
    (`with_norm`, `four_squares`).
- **Integer factoring helper.**  New module `hyprat.intfactor`
  (`is_probable_prime`, `factorint`, `primes_upto`, `sqrt_mod_prime`) using
  the Baillie-PSW test and Pollard-Brent rho; `sympy` is used only when
  asked for.
- `Hy.is_lipschitz()`, `Hy.is_hurwitz()`, and `Hy.embed(rank)`.
- **Split-hypercomplex numbers.**  Each level of a `Hy` carries a sign `mu`
  (any nonzero rational, default -1): `Hy(real, imag, mu=...)`, `signs=`
  keywords on the factory methods, `norm_squared()`, and exact zero-divisor
  tests (`is_null()`, `is_zero_divisor()`, `annihilator()`).
- **`gint` interoperability.**  `Hy.is_gaussian()`, `Hy.from_gint()`,
  `Hy.to_qi()`, `Hy.to_zi()`, and `Hy.parse(..., unit="i"|"j")`.
- Regular-representation matrices: `Hy.to_matrix()` and `Hy.from_matrix()`.
- Interoperability with SymPy, `numpy-quaternion`, and `quaternionic`.
- Documentation: usage guide sections for split-hypercomplex numbers and
  Hurwitz integers, and a bibliography.

### Changed

- Full type annotations on `Hu`, `intfactor`, and the module helpers in
  `hyprat.hypercomplex`; the `__main__` demo became `_self_test()`.

## [0.1.0]

- Initial release: the immutable `Hy` class (Cayley-Dickson construction
  over the rationals), arithmetic, parsing, random values, LaTeX output.
