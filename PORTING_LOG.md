# Porting log

One entry per phase. Each records what was validated against MATLAB, the
tolerance used, deliberate deviations, and — importantly — **what was not
checked**. Gaps are stated, not skipped.

Golden-master tolerance is `rtol = 1e-10` throughout unless noted.

---

## Phase 0 — blockers and harness

**Validated:** that the MATLAB source runs at all under the reference
environment, since every fixture depends on it.

| script | result |
|---|---|
| `Primer/VARToolbox_Primer.m` | **runs** after one-line path patch; 31 figures written |
| `Replic/SW2001/GO_SW2001.m` | **runs** clean (31 s) |
| `Replic/BQ1989/GO_BQ1989.m` | numerics complete; **fails at final `SaveFigure`** |
| `Replic/Uhlig2005/GO_Uhlig2005.m` | numerics complete; **fails at final `SaveFigure`** |
| `Replic/GK2015/GO_GK2015.m` | numerics complete; **fails at final `SaveFigure`** |

**Findings:**

1. `Primer/VARToolbox_Primer.m:6` hardcodes `/Users/jambro/GDrive/VAR-Toolbox/v3dot1`.
   Patched in a scratch copy — `v3dot1/` is never written to. This was the
   one true blocker.
2. The three `SaveFigure` failures are `SaveFigure(...,1)`, the `quality=1`
   Ghostscript path, which calls `export_fig` — bundled in `v3dot0/ExportFig`
   but **dropped from `v3dot1`**. This is the documented gotcha, confirmed.
   All three are the *last statement* of their script, so every numerical
   result is produced before the failure. Not a blocker for fixtures, since
   generators do no plotting.
3. The `Replic/*/GO_*.m` scripts open with `clear all`, which wipes the
   workspace of any driver that loops over them. Fixture generators are
   therefore written as **functions**, not scripts.
4. `Replic/*/GO_*.m` do **not** hardcode paths (contrary to the brief's
   assumption) — they rely on the toolbox already being on the path.

**Harness:** `test/fixtures/gen/*.m` (committed generators) →
`test/fixtures/*.mat` (committed output) → `MANIFEST.toml` (two hashes per
fixture). `runtests.jl` verifies them before running anything. The suite
needs no MATLAB licence.

**Correction (found late, with the MATLAB MCP restored).** This paragraph
originally claimed a single SHA-256 over the file bytes made "a fixture that
drifted from its generator fail loudly". **That was false.** MATLAB stamps a
creation time into every `.mat` header —

```
MATLAB 5.0 MAT-file, Platform: MACA64, Created on: Fri Jul 31 00:20:32 2026
```

— so the byte hash changes on *every* regeneration regardless of content.
Demonstrated: regenerating `phase1.mat` from an unchanged generator produced
a different file hash (`9f003e3e…` → `51c48b7e…`) while all 115 fields
compared bit-identical. A byte hash detects corruption of the committed
file; it cannot detect generator drift, which is the thing that actually
matters.

Fixed by adding `content_sha256`, a canonical hash over the *data*
(`test/fixtures/content_hash.jl`): keys sorted, types tagged, sizes
included, numeric blocks hashed from raw bytes. It is stable across
regeneration — verified — so drift now genuinely changes it. The test suite
asserts on `content_sha256`; the byte hash is recorded for integrity and
downgraded to an informational message.

Six negative tests keep the check from passing vacuously: perturbing a value
by 1e-12, adding a key, removing a key and introducing a NaN must each
change the hash, while reordering keys must not.

**Not checked:** the `quality=1` export path (out of scope with plotting);
whether the Primer's *numbers* are correct, only that it completes.

---

## Phase 1 — Utils + Auxiliary (+ the OLS engine)

**Validated against:** `CommonSample`, `VARmakelags`, `VARmakexy` (all four
`const` values), `lag`, `trimr`, `L`, `seqa`, `ptrend`, `getqr`, `Num2NaN`,
`NaN2Num`, `prctile`, `tdis_prb`, `tdis_inv`, `beta_pdf`, `beta_inv`,
`fdis_prb`, `nanmean`, `nansum`, `nanstd`, `nanvar`, `nansem`, `nanmedian`,
`OLSmodel` (`const` 0/1/2, all 17 output fields).

**Tolerance:** `rtol = 1e-10`. Achieved agreement is substantially tighter
— `tdis_inv` matches to 1.7e-15 relative.

**Result:** 125 / 125 tests pass.

### M1 — `prctile` (confirmed and handled)

MATLAB's `prctile` is the Hazen / type-5 definition; Julia's default
`quantile` is type 7. Measured on the fixture vector:

| p | MATLAB | Julia default | Julia `alpha=beta=0.5` |
|---|---|---|---|
| 2.5 | 1.4000 | 1.54 | 1.4000 |
| 95 | 9.6000 | 9.32 | 9.6000 |

All call sites route through `VARToolbox._prctile`. A test asserts that the
*naive* translation does **not** match, so the distinction cannot silently
regress.

### M3 — hand-rolled distributions (confirmed; replicated, not substituted)

`tdis_prb`/`tdis_inv`/`beta_inv`/`beta_pdf`/`fdis_prb` use base MATLAB's
`betainc` — **no Statistics Toolbox dependency**, contrary to what the
Auxiliary headers imply. Two of them could not be replaced by
`Distributions.jl` closed forms without breaking agreement:

- **`tdis_prb` clamps** `x2` to `1 - 1e-12`. Since `Beta(n/2, 1/2)` is
  singular at 1, this perturbs the result by ~1e-6 near `x = 0` — four
  orders of magnitude above the test tolerance. Clamp replicated.
- **`tdis_inv` loses ~7 digits near `p = 0.5`.** `beta_inv` stops at a
  Newton residual of ~1e-14 and the final `sqrt` amplifies it. MATLAB
  returns `3.2148354647791181e-07` where the exact answer is `0`; this port
  reproduces that to 16 significant digits. Harmless for `OLSmodel`'s
  `tdis_inv(0.025, nobs)`, but pinned by test.

### Upstream defects found, replicated, and pinned by test

1. **`CommonSample`'s `lo` is not the trailing-NaN count.** Its loop never
   stops at the first non-NaN, so `lo` counts *every* NaN row outside the
   leading run. Coincides with the documented meaning only when the data has
   no interior gaps. The fixture deliberately includes an interior NaN row;
   the test asserts `lo == 3`, not `2`.
2. **`nanmedian` turns an exactly-zero median into `NaN`** (`i = find(y==0);
   y(i) = i + nan;`). Replicated and pinned.
3. **`OLSmodel`'s `const == 3` is broken.** It prepends two columns
   (`[ones trend.^2]`) but increments `nvar` by three, so `xpxi` is built at
   the wrong dimension and MATLAB errors. Note also that `VARmakexy`'s
   `const == 3` prepends *three* columns — the two functions disagree about
   what `3` means. **Deviation:** rather than replicate a guaranteed crash,
   `OLSmodel` throws an `ArgumentError` naming the defect. The fixture
   records that MATLAB errors here.
4. **`OLSmodel`'s `tprob` uses `nobs` degrees of freedom, not `nobs - nvar`.**
   Replicated. `VARmodel` recomputes its own `tprob` with the correct
   `nobs - ncoeff`, so per-equation `tprob` inside a fitted VAR differs from
   `OLSmodel`'s — that is upstream behaviour, not a port artefact.
5. **`L`'s sign convention is inverted from its name**: positive `nlag` is a
   *lead*. Preserved, with a docstring warning.
6. **`Utils/columns.m` declares `function c = cols(DATA)`** — filename and
   function name disagree. MATLAB dispatches on the filename so it works.

### Deliberate deviations

- **`cols`, `rows`, `columns`, `vec` are not exported.** They are MATLAB
  shims for `size(X,2)`, `size(X,1)` and `Base.vec`. Kept as unexported
  internals (`_cols`, `_rows`, `_vec`) so the package does not claim such
  generic names in a user's namespace.
- **`lag` is not exported** for the same reason; reachable as
  `VARToolbox.lag`.
- **`OLSOutput.const` renamed to `constant`** — `const` is reserved in Julia.
  This rename propagates to `VARModel` in Phase 2.
- **`nanmovavg` and `nancumsum` are not ported.** `nancumsum` is referenced
  nowhere outside `Auxiliary/`. `nanmovavg` is broken upstream: its inner
  loop reads from the output array `y` (all `NaN` at that point) rather than
  the input `x`, so it returns all-`NaN` for every input, and its `aux_x`
  local is assigned but never used. Porting a function that cannot return a
  non-NaN value serves no one.
- **`nanmax`/`nanmin`** are legacy shims that forward to `max`/`min`;
  provided for API parity only.

**Not checked:** `adf`, `ztcrit`, `winsor`, `censor`, `roundn`, `tdiff`,
`XoX`, `datatreat`, `cell2num`, `roundnum2cell`, `NoSpace`, `TabPrint`,
`mprint`, `m2tex`, `ws2struct`, `clearex`, `SupTitle`, `rgb`, `hatchfill2`.
Of these, only `roundnum2cell`/`TabPrint`/`mprint` are reachable from the
core call graph, and only from the *printing* functions (`VARprint`,
`OLSprint`, `ARDLprint`) — deferred to Phase 2. The rest are either
plotting-layer (deferred with `Figure/`) or unreferenced by the core.

---

## Phase 2 — core estimation

**Validated against:** `VARoption` (all 20 defaults), `VARmodel` (6
lag/deterministic configurations plus all 3 `nlag` vs `nlag_ex` branches
plus real Stock-Watson data), `ARDLmodel` (3 configurations).

**Tolerance:** `rtol = 1e-10`. **Result:** 581 / 581 tests pass.

Fixtures use real SW2001 data at exactly the configuration `GO_SW2001.m`
uses (`nlag = 4`, `const = 1`), so a Phase 6 end-to-end discrepancy can be
localised to identification rather than estimation. Agreement there is 2e-12
absolute on a coefficient matrix spanning 0.0042 to 1.97.

### The 17 `eval` sites

16 of them are gone: `VARModel.eq::Vector{EquationResult}`, indexed
`VAR.eq[j]`, replaces the 11 `eval` writes at `VARmodel.m:107-121` and the 5
reads at `VARprint.m:129-176`. The 17th (`LPmodel.m:132`, per-horizon
labels) is a different pattern and is handled in Phase 5.

### Upstream behaviour replicated and documented

1. **`VARmodel` recomputes `tprob` on `nobse - ncoeff` dof**, where `ncoeff
   = nvar*nlag` counts only lag coefficients — excluding the constant and
   any exogenous regressors. `OLSmodel` uses `nobs`. The two disagree by
   construction; the `VARmodel` value is what `VAR.eq[j].tprob` carries.
2. **`ARDLmodel` uses two different dof conventions internally**:
   `tdis_inv(.025, nobse)` for `bint` but `tdis_prb(tstat, nobs)` for
   `tprob`. So its confidence intervals and p-values are not mutually
   consistent. Replicated.
3. **`ARDLmodel.nvar` counts coefficients, not variables** (`ncoeff +
   ncoeff_ex + const`). Misleading name kept for API parity.
4. **`VARmodel`'s `const` docstring bug fixed, behaviour unchanged** — the
   agreed carve-out. Default is 1.

### Notes on numerical fidelity

- `Ft` is computed with `cholesky(Symmetric(X'X))`, matching MATLAB's
  dispatch on symmetric positive-definite systems. Julia's generic `\` uses
  LU with partial pivoting; both are correct but they round differently, and
  matching the algorithm keeps agreement near machine precision.
- **Fixture input data is generated by an explicit LCG, not `rand`.** The
  first draft used smooth trigonometric series, which made each variable
  nearly a linear combination of its own lags and produced designs with
  `RCOND ~ 1e-19`. Comparing two implementations at `rtol = 1e-10` on a
  singular system is meaningless. White-noise-like input keeps the design
  well conditioned, and an explicit LCG keeps the fixture byte-reproducible
  without depending on MATLAB's RNG.
- **Test tolerance policy refined.** `approxeq` now passes an element when
  it is close relatively *or* relative to the array's own scale
  (`atol = rtol * maxabs`). A VAR coefficient matrix spans four orders of
  magnitude; demanding that the smallest coefficient agree to `rtol` in its
  own units is a test of the linear-algebra backend, not of the port. The
  scaled-atol form still catches a single element that is genuinely wrong,
  which a norm-based `isapprox` would hide.

### Deferred within Phase 2

**`Stats/` and the print functions are not yet ported.** `VARprint`,
`OLSprint`, `ARDLprint` (and their dependencies `TabPrint`, `mprint`,
`roundnum2cell`) are a display layer with no effect on any numerical result;
`Stats/` (`SummStats`, `CorrTable`, `MovAvg`, `MovCorr`, `PairCorr`,
`CrossCorrelation`, …) is independent of the VAR pipeline entirely. Both are
scheduled after Phase 5 so that identification, error bands and local
projections — the parts users actually depend on — land first.

Note for whoever picks up `Stats/`: `SummStats.m` calls `skewness` and
`kurtosis`, which **are** Statistics Toolbox functions. That is an
additional toolbox dependency beyond the six `prctile`/`norminv` sites
catalogued in the brief.

---

## Phase 3 — identification and IR/VD/HD

**Validated against:** `VARir` (all five `ident` schemes, plus `recurs`,
`impact` and `shut` variants), `VARvd`, `VARhd` (including the exogenous
branch), `SignRestrictions` (`sr_hor = 1` and `sr_hor = 4`), `SR` end to
end, `VARdrawpost`.

**Tolerance:** `rtol = 1e-10`, except the Gertler-Karadi IV block at `1e-6`
(justified below). **Result:** 740 / 740 tests pass.

### M2 realised — sign restrictions validated exactly, not distributionally

The brief's plan was to compare bootstrap and rotation output
distributionally at 1–2%. Instead, `gen/shim/SignRestrictions.m` — a copy of
the upstream file whose **only** change is routing its two `randn(` call
sites through a recording wrapper (`diff` confirms two lines) — saves the
exact draw sequence MATLAB consumed. The Julia side replays it through a
`DrawSource`.

Consequence: `SignRestrictions` and the whole of `SR` (with `sr_mod = 0`,
which removes the only other stochastic step) are **exact golden-master
checks at `rtol = 1e-10`**, covering `Ball`, `IRall`, `VDall`, the median
and percentile bands, and the historical decompositions. A test also asserts
the Julia run consumed exactly as many draws as MATLAB did, which confirms
both implementations accepted and rejected the same rotations.

`gen/shim/make_shim.py` regenerates the shim in byte mode, preserving the
upstream CRLF line endings so the two-line diff stays auditable.

### Layout finding: IR and VD are indexed differently

`CLAUDE.md` states that `IR` is `(nsteps × nvar × nshocks)` and that "`VD`
matches". **It does not.** Verified numerically:

- `IR[step, variable, shock]` — `IR[1, :, 1]` equals column 1 of `B`.
- `VD[step, shock, variable]` — `sum(VD[h, :, k]) == 100` for every horizon
  and variable, while summing over the third index gives 120.9 and 46.7.

`HD.shock` follows `VD`'s convention, not `IR`'s. All three are pinned by
test and documented with admonitions on the respective functions.

### Upstream defect: `SR` returns `IR`/`VD`/`HD` from the wrong draw

`SR.m` files each draw's model under a label built from `jj` **before** `jj`
is incremented, so accepted draw `k` is stored as `"draw(k-1)"`. At the end
it selects `sel` — the accepted draw whose `B` is closest to the median —
and reads back `VAR_draw.("draw" + sel)`, which is draw `sel+1`.

Verified on Stock-Watson data with `sr_mod = 0` (so all draws share one
model and the mapping is unambiguous): **`SRout.B` was accepted draw 24
while `SRout.IR` matched accepted draw 25 to 0.0e+00.** So the impulse
responses, variance decomposition and historical decomposition that `SR`
returns as its point estimate do not correspond to the `B` it returns
alongside them.

There is also a latent crash: when `sel == ndraws`, the label
`"draw(ndraws)"` was never created and MATLAB errors on a non-existent
field. Probability roughly `1/ndraws` per call.

Replicated by default so golden-master comparison stays meaningful, with
`fix_draw_index = true` available to use the draw that actually corresponds
to `B` (and which also removes the crash). Both behaviours are pinned by
test. The `med`/`inf`/`sup` bands are computed across all draws and are
unaffected.

### Bug found in this port by the fixtures

`_wold` initially allocated `Fp` with `nlag` slices, mirroring MATLAB's
`zeros(nvar,nvar,nlag)` preallocation. But MATLAB's else-branch assigns
`Fp(:,:,ii) = zeros(nvar,nvar)` for `ii > nlag`, which **grows** the array
to `nsteps`, and the Wold recursion indexes up to `nsteps-1`. Allocating
`max(nlag, nsteps)` fixed it. Caught immediately by the golden-master
comparison of `VAR.Fp`.

### Tolerance justification — the IV block

The Gertler-Karadi specification is 12 lags of 4 variables plus a constant:
49 coefficients on 384 observations of persistent macro series. `cond(X)` is
about 4.7e4, so `cond(X'X)` is about 2.2e9 and solving through the normal
equations admits relative error of order `cond(X'X)·eps ≈ 5e-7` in any
implementation.

Measured difference against MATLAB is **6.5e-8 norm-relative** (3.1e-6
absolute on coefficients up to 32.1) — an order of magnitude inside that
bound. Both results are equally valid solutions of the same ill-conditioned
system, so this block runs at `rtol = 1e-6`. The test asserts
`cond(X'X) > 1e8` alongside, so the justification is self-checking: if the
design ever becomes well conditioned the loosened tolerance stops being
warranted.

Note this conditioning is inherent to what the toolbox does, not to the
fixture: `GO_GK2015.m` uses exactly this specification.

### Other findings

- **`GO_GK2015.m` applies `Num2NaN` before selecting columns.** The sheet
  encodes missing values as the sentinel `123456789` and the `ff4_tc`
  instrument is only populated over part of the sample. A first draft of the
  generator skipped this and produced an IV first stage with
  `RCOND ~ 1.5e-16`. Worth flagging for anyone writing new example scripts.
- **`VARhd`'s exogenous contribution ignores lags of the exogenous
  variables.** It uses only `F[:, nvar*nlag+const+ii]`, the contemporaneous
  coefficient. With `nlag_ex > 0` the lagged exogenous coefficients are
  silently omitted, so `HD.endo` does not reconstruct the data exactly.
  Replicated and documented.
- **`SignRestrictions` returns `nothing` on rotation-budget exhaustion and
  does not raise** — its error path is commented out upstream. Pinned by a
  test using deliberately impossible restrictions. `SR`'s separate
  `sr_draw` budget is the layer that does raise.

### Phase 3b — gap closed: IV combined with sign restrictions

The original Phase 3 entry recorded the `whereToStart > 1` branch of
`SignRestrictions` as untested. That branch combines an
instrument-identified first column (`VAR.Biv`) with sign restrictions on the
remaining shocks; it is the only consumer of the `randn(dy,1)` draw site and
the only path that reads `VAR.sigma_b` rather than `VAR.sigma`. The
square-`SIGN` fixtures covered none of it.

Now covered by `gen_phase3b.m` / `test_phase3b.jl`, exercising the documented
two-stage sequence on Gertler-Karadi data: `VARir` with `ident = "iv"` to
populate `Biv` and `sigma_b`, then `SR` with a 4×3 `SIGN` that omits the
instrumented shock's column (so `whereToStart = 2`).

Validated: `Biv`, `sigma_b`, and the resulting `B` against MATLAB at
`rtol = 1e-6` (the same conditioning justification as the rest of the IV
work). Also asserted, so the test cannot pass vacuously:

- the recorded draw sequence contains **both** `(nvar, 1)` vectors and a
  square rotation matrix — if the `(nvar, 1)` draws were absent, the branch
  under test was never entered;
- `B`'s first column still matches `Biv` up to sign, which is the point of
  the two-stage sequence;
- the remaining columns satisfy the imposed sign pattern;
- both dimension guards fire — `SIGN` wider than tall, and a `SIGN` whose
  implied number of pre-identified columns disagrees with `Biv`.

---

## Phase 4 — error bands

**Validated against:** `VARirband` (standard and wild bootstrap; `short` and
`long` identification; `pctg = 95` and `68`; with an exogenous variable;
and the `iv` + `wild` branch) and `VARvdband` (standard and wild).

**Tolerance:** `rtol = 1e-10`, except the Gertler-Karadi IV block at `1e-6`
for the conditioning reason given in Phase 3. **Result:** 830 / 830 tests
pass.

### M2, second application: bands are exact, not distributional

The brief proposed validating bootstrap bands by comparing summary
statistics over ~10,000 draws at 1–2% relative tolerance. That tolerance is
*wider than the `prctile` defect M1 identifies* — it would have passed a
build in which every band was computed from the wrong quantile definition.

Instead, `gen/shim/VARirband.m` and `gen/shim/VARvdband.m` route their
`rand(` call sites through a recording wrapper (3 and 2 sites respectively;
`diff` confirms only those lines change) and the recorded uniforms are
replayed in Julia through a `DrawSource`. Every band is therefore compared
elementwise at `rtol = 1e-10`, over `INF`, `SUP`, `MED` and `BAR`.

`DrawSource` tracks normal and uniform pools separately, so a pool recorded
from `randn` can never be consumed by a `rand` call site. Exhausting an
injected pool raises rather than falling back to sampling — a golden-master
test that quietly stopped being one would be worse than no test.

### Behaviour preserved

- **`VARirband` has an `iv` wild-bootstrap branch; `VARvdband` does not.**
  With `method = "wild"`, `VARirband` checks `ident == "iv"` and resamples
  the instrument alongside the residuals
  (`Z = [IV(1:nlag,:); IV(nlag+1:end,:).*rr]`); `VARvdband` always takes the
  plain `rand(nobs,1)` path. Replicated. It rarely bites in practice
  because `VARvd` refuses `ident = "iv"` outright, but it does mean the two
  functions consume different numbers of draws for the same options — which
  matters precisely when injecting recorded draws.
- **Draws with `maxEig >= 0.9999` are discarded and redrawn**, so `ndraws`
  counts accepted replications rather than attempts, and there is no cap on
  attempts. An explosive point estimate loops indefinitely. Upstream.
- **`VARvdband.m` hardcodes its progress interval as `10*ww`** instead of
  reading `VARopt.mult` as `VARirband.m` does. Not reproduced — this port
  prints no progress at all — and noted only because it is a real
  inconsistency between two otherwise near-identical functions.
- Bands use `_prctile` (M1), so they inherit MATLAB's Hazen/type-5
  definition rather than Julia's default.

**Not checked:** the rejection path itself (no fixture drives a draw to
`maxEig >= 0.9999`, so the resample-and-retry branch is exercised only
incidentally); `VARvdband` with an exogenous variable.

---

## Phase 5 — local projections

**Validated against:** `LPoption`, `LPmakex`, `LPmodel` (with lags, unit
shock, without lags, with exogenous regressors, and at `pctg = 68`).

**Tolerance:** `rtol = 1e-10`. No RNG is involved. **Result:** 1050 / 1050
tests pass.

Kept as the independent API it is upstream: its own options struct, its own
result type, no interaction with `VARir`/`VARvd`/`VARhd`.

### The 17th `eval` site

`LPmodel.m:132` builds `LPout.h1`, `LPout.h2`, … one horizon at a time. This
is the only `eval` site that is *not* the per-equation pattern, and it is
now `LPOutput.h::Vector{HorizonResult}`, indexed `LPout.h[hh]`. **All 17
`eval` sites in the toolbox are now eliminated.**

### Upstream defects found

1. **`LPoption.m` does not define `nlag` or `const`, but `LPmodel.m` reads
   both on its 8th and 9th lines.** Calling `LPmodel` with an unmodified
   options struct fails in MATLAB with a bare "Reference to non-existent
   field 'nlag'". The file's own guards (`if ~exist('nlag','var')`,
   `if ~exist('const','var')`) are dead code — the variables were assigned
   from `LPopt` two lines earlier, so they can never fire.

   **Deviation:** this port declares both fields. `nlag` defaults to
   `nothing` and raises an `ArgumentError` naming the problem, preserving
   the contract that it is mandatory while replacing an obscure
   field-access failure with an actionable message. Pinned by a test that
   also asserts the MATLAB struct genuinely lacks the fields.

2. **`bstd_HW` is assigned twice and holds Newey-West values.**

   ```matlab
   LPout.(aux{1}).bstd_HW = OLSout.bstd_HW;
   LPout.(aux{1}).bstd_HW = OLSout.bstd_NW;   % overwrites the previous line
   ```

   So the field named for White standard errors carries Newey-West ones,
   and the White values are lost. Replicated — `HorizonResult.bstd_HW`
   matches MATLAB — with the discarded value also exposed as
   `bstd_White`. Tests pin that the stored field equals `bstd_NW`, that
   `bstd_White` equals `bstd_HW`, and that the two genuinely differ.

3. **The bands do not use the field the model stores.** `INF`/`SUP` are
   computed from `OLSout.bstd_HW` — the *White* errors — while the stored
   `bstd_HW` field holds Newey-West. So the reported bands cannot be
   reconstructed from the reported standard errors. Pinned by test.

4. **`EXOG` and `LAGS` row-count checks are unreachable.** Both are nested
   inside `if nobsS ~= nobsENDO` and placed *after* its `error(...)` call.
   **Deviation:** this port checks all three dimensions properly. This
   cannot change the result of any input MATLAB accepts — it only rejects
   inputs MATLAB would have silently mis-handled.

### Behaviour worth knowing

- **With `LAGS` empty the projection has no intercept at all**, regardless
  of `const_`. The regression is run as `OLSmodel(Y, X, 0)` and the constant
  enters only through `VARmakexy(LAGS, nlag, const_)`. Pinned by a test
  showing `const_ = 0` and `const_ = 1` give identical results in that case.
- **Bands are asymptotic Normal, not bootstrapped**, and carry no correction
  for the serial correlation that overlapping horizons induce by
  construction. They are therefore anti-conservative at longer horizons.
  Upstream's choice; documented on `LPmodel` so a user does not mistake
  them for the bootstrap bands `VARirband` produces.
- `LPmodel` projects only `ENDO`'s **first column**.
- `zscore` (used for `impact = 0`) and `norminv` are Statistics Toolbox
  functions — two more toolbox dependencies beyond those catalogued in the
  brief. Mapped to `(s .- mean(s)) ./ std(s)` and `quantile(Normal(), ·)`.

**Not checked:** `LPmodel` with multi-column `S`.

---

## Phase 6 — end-to-end replication

**Validated against:** all four published replications, reproduced as Julia
functions in `examples/replications.jl` reading the **same** `.xlsx`
fixtures as the MATLAB scripts.

| replication | identification | spec | result |
|---|---|---|---|
| Stock & Watson (2001, JEP) | recursive | 3 vars, 4 lags, 24 steps, 1000 bootstrap draws | exact, `rtol = 1e-10` |
| Blanchard & Quah (1989, AER) | long-run | 2 vars, 8 lags, 40 steps, 1000 draws | exact, `rtol = 1e-10` |
| Gertler & Karadi (2015, AEJ) | external instrument + recursive | 4 vars, 12 lags, 48 steps, 200 wild draws | `rtol = 1e-6` (conditioning) |
| Uhlig (2005, JME) | sign restrictions | 6 vars, 12 lags, 60 steps, 100 draws, `sr_mod = 1` | exact, `rtol = 1e-10` |

**Result:** 1524 / 1524 tests pass across all phases.

### Comparison by number, not by eye

The brief asked for figures compared "by eye and by number". Comparison by
eye is not evidence, so every replication is asserted elementwise against
MATLAB output — **including the bootstrap bands and the sign-restriction
draws**, which are exact rather than distributional because the draw
sequences are recorded and replayed (M2).

Uhlig runs with `sr_mod = 1`, so each draw also redraws `(sigma, F)` from
the posterior through `wishrnd`/`mvnrnd` — streams that cannot be
reproduced across languages under any seeding. A fourth shim appends three
lines to `VARdrawpost.m` that record the draw it produced; injecting those
alongside the rotation draws makes even the sign-restriction replication an
exact comparison.

### Beyond agreement: the replications are checked for economic content

Numerical agreement with MATLAB proves the port faithful, not that either is
correct. Each replication therefore also asserts its identifying content:

- **Stock-Watson**: the recursive ordering binds — a funds-rate shock moves
  neither unemployment nor inflation on impact; every row of Table 1.B sums
  to 100.
- **Blanchard-Quah**: the identifying restriction binds — the cumulated GDP
  response to the demand shock dies out (below 2% of its own peak at horizon
  40) while the supply shock's does not (above 50% of peak).
- **Gertler-Karadi**: the instrument does real work — IV and recursive
  responses differ by more than 1%; `B` has only its first column filled.
- **Uhlig**: every accepted draw satisfies the imposed sign pattern, and the
  median impact responses move as monetary policy should (prices, commodity
  prices and nonborrowed reserves down; funds rate up).

### Data loading

`load_replication_data` reads the sheets with `XLSX.jl` and is asserted to
match `xlsread` elementwise. `XLSX` is a **test/example dependency only** —
`VARToolbox` itself does no file I/O and does not depend on it.

The `Num2NaN` sentinel conversion is applied on load. This is not cosmetic:
the Gertler-Karadi instrument is populated over only part of the sample, and
leaving `123456789` in place makes its first-stage regression singular
(`RCOND ~ 1.5e-16`).

### Deviation

Uhlig runs at `ndraws = 100` rather than the script's 500, purely to keep
the recorded posterior draws (a 73×6 coefficient matrix per draw) to a
reasonable fixture size. Both languages use the reduced count, so the
comparison is unaffected; only the width of the reported bands differs from
the published figure.

---

## Stats/ — moving-window transforms and correlations

**Validated against:** `MovAvg`, `MovSum`, `MovStd`, `MovAvgCent`,
`MovCorr`, `MovCorrCent`, `censor`, `CorrTable` (listwise and pairwise),
`PairCorr`, `CrossCorrelation`.

**Tolerance:** `rtol = 1e-10`. Deterministic throughout. **Result:** 1595 /
1595 tests pass across all phases.

### Upstream inconsistencies replicated and pinned

1. **`window` means different things in parallel functions.** In `MovAvg`,
   `MovSum` and `MovStd` it is a *total* window length; in `MovAvgCent` and
   `MovCorrCent` it is a *half-width*, so the window spans `2*window+1`
   rows. Pinned by a test asserting `MovAvgCent(X, 4)[5] == mean(X[1:9])`.
2. **NaN handling differs between the trailing and centred versions.**
   `MovAvg` uses a plain `mean`, so a NaN anywhere in the window
   propagates; `MovAvgCent` uses `nanmean`, so NaNs are skipped. Pinned by
   a fixture with scattered NaNs showing one propagates and the other
   does not.
3. **`CorrTable` does not blank an exactly-zero upper-triangular entry.**
   It uses `CORR(find(triu(CORR))) = NaN`, and `find` returns only non-zero
   elements, so a correlation of exactly `0.0` above the diagonal survives
   as `0.0` rather than becoming `NaN`. Replicated.
4. **`PairCorr` takes logs unconditionally**, with no positivity check, and
   blanks any column whose *first* observation is NaN (not any NaN).
   Replicated; documented that only strictly positive levels should be
   passed.

### Not ported from Stats/

`SummStats`, `CorrTableUnbalanced`, `CorrUnbalanced`,
`PairCorrUnbalanced`, `CrossWeightAverage`. `SummStats` additionally
requires `adf` + `ztcrit` (a 224-line augmented Dickey-Fuller routine with
a hardcoded critical-value table) and MATLAB's `skewness`/`kurtosis` —
**two more Statistics Toolbox dependencies not catalogued in the brief**.
The `*Unbalanced` variants are alternative NaN-handling paths over the same
statistics.

Only the *numeric* outputs of `CorrTable` and `PairCorr` are ported; both
also return cell-array tables and print through `mprint`, which belongs to
the display layer below.

---

## Phase 8 — the plotting layer

**Scope.** The six plot functions in `VAR/` (`VARirplot`, `VARvdplot`,
`VARhdplot`, `SRirplot`, `SRvdplot`, `SRhdplot`) and the `Figure/`
primitives they stand on (`PlotSwathe` + `PlotSwatheOption`, `AreaPlot`,
`cmap`, `DatesPlot`, `FigSize`, `SaveFigure`, plus the `LegOption`/
`LegSubplot` bottom-legend behaviour and `SupTitle`). Shipped as the
package extension `ext/VARToolboxPlotsExt/` with a weak Plots.jl (GR)
dependency, per the brief: core estimation never loads a plotting stack.
Also `examples/figures.jl`, which regenerates every figure the MATLAB
toolbox produces for the four replications into `examples/figures/`.

### The fidelity target is v3dot1 + v3dot0's `quality==2` branches

v3dot1 dropped the `quality==2` save branch from all six plot functions
while `VARoption.m:31` defaults `quality = 2` — so the stock v3dot1 plot
layer **saves nothing** for `GO_SW2001.m`/`GO_BQ1989.m`, and the committed
upstream reference PDFs demonstrably embody v3dot0's behaviour (the VD
figure shows the bottom `LegSubplot` strip that only exists in v3dot0's
`quality==2` branch). `diff` confirms the v3dot0 and v3dot1 versions of
`VARirplot`/`VARvdplot`/`VARhdplot` differ *only* in headers and the
save/`clf` branches, so "v3dot1 logic with the v3dot0 branches restored"
is a well-defined single target, and the MATLAB reference figures below
were produced with verbatim v3dot0 copies shadowing v3dot1 on the path.

### How it was validated

1. **Curve identity by construction.** `examples/figures.jl` replays the
   recorded draws in `test/fixtures/phase6.mat`; a scratch MATLAB harness
   re-ran the four GO-script pipelines with the same seeds and asserted
   its band/SR arrays **bit-identical** (`isequaln`) to that fixture, then
   rendered the same 12 figures with MATLAB R2026a's own plot layer. Every
   plotted curve is therefore numerically identical on both sides, and the
   side-by-side comparison isolates pure rendering.
2. **Visual comparison** of all 12 figure pairs (MATLAB left, Julia right)
   reviewed at 900 px; curves, layouts, colours, legends and date axes
   match. Accepted rendering differences are listed below.
3. **Primitive unit tests** (`test/test_phase8.jl`): `cmap` against the 9
   hard-coded rows of `cmap.m`; `_date_ticks` against `XTick`/
   `XTickLabel`/`XLim` dumped from MATLAB R2026a for quarterly, Q4-start,
   annual and monthly cases; `PlotSwathe`/`AreaPlot` series data, stacking
   order, fill colours and NaN handling.
4. **Plot-object assertions**: each function's returned `Plots.Plot`
   carries exactly the input arrays (median series `==` `IR`, band series
   `==` `INF`/`SUP`, HD data line `==` row sums of `HD.shock`), the right
   subplot counts, titles, and output files (`%PDF` magic, one file per
   shock/variable with upstream's names). One test per `pick` meaning.
5. **Determinism**: two consecutive `generate_all_figures()` runs produce
   raster-identical PDFs (`pdftoppm` SHA-256 over pages).

### Found by this phase: the Uhlig fixture didn't match `GO_Uhlig2005.m`

The first figure comparison showed Julia's Uhlig bands far wider than the
committed upstream PDF — more than draw noise could explain. Cause: the
Phase 6 fixture generator (and `examples/replications.jl`) had silently
left `VARopt.sr_hor` and `VARopt.pctg` at their defaults (1, 95) where
`GO_Uhlig2005.m` sets **6 and 68**. Both languages agreed with each other
at `1e-10` throughout — the port was faithful to a *variant* of the paper,
and no numeric test could catch it. Fixed in `gen_phase6.m` and
`uhlig_2005(...)`; `phase6.mat` regenerated (verified: all 56 SW/BQ/GK
fields bit-unchanged, only the 9 Uhlig result fields changed, plus new
`uh_sr_hor`/`uh_pctg` fields); MANIFEST updated. This is exactly the class
of error the figure-replication exercise exists to catch.

### Deviations (beyond replicating v3dot0's save behaviour)

1. **All `quality` levels write a vector PDF.** Upstream: `0` → triple
   `print -dpdf -r100` (raster workaround), `1` → `export_fig`
   (not shipped in v3dot1 — always crashes), `2` → `exportgraphics`.
   Julia's native vector export supersedes all three; the argument is
   accepted and ignored.
2. **`VARirplot` clears between shocks.** v3dot1 comments out
   `clf('reset')`/`close all`, so successive shocks overplot into one
   axes; v3dot0 (and the committed reference figures) clear. Each shock
   gets a fresh figure.
3. **Always-crash repairs**, same policy as Phases 2–5: `VARhdplot`'s
   `quality==0` legend references undefined `vsnames` (→ `snames`) and the
   HD `suptitle` branches an undefined loop index `jj` (→ current
   variable). `SRhdplot.m:83`'s use of `vnames` for the legend is a bug
   but *not* a crash — replicated.
4. **Marker `'*'` → `:star6`** (markersize 4): GR has no stroke-asterisk
   marker glyph.
5. **`LegSubplot` → a dedicated bottom legend row** (frameless subplot,
   `legend_columns`, transparent box): Plots has no floating figure-level
   legend. Geometry differs slightly (a reserved ~10% row vs. an overlay).
6. **`SupTitle` → `plot_title`** without upstream's manual axis-shrinking
   geometry. Only reachable via `suptitle == 1`, which no toolbox script
   sets.
7. **`FigSize()`'s no-arg full-screen variant is not ported** (meaningless
   headless); `FigSize(x, y)` returns a pixel tuple (1 px = 1 PDF pt in
   GR, verified via MediaBox) rather than resizing a current figure —
   there is no current-figure state in Plots.
8. **The plot functions return their `Plots.Plot` objects** (MATLAB
   returns nothing). Benign addition; it is what makes the object-level
   tests possible.
9. **`cmap(n)` throws for `n > 9`** instead of falling back to rows of
   MATLAB's `parula`; no toolbox figure has more than 9 stacked series.
10. **Fonts**: GR's built-in Helvetica-like default instead of forced
    Helvetica — GR's named-font TTF path lacks the Unicode minus and
    renders every negative tick label as `?`. Titles pin
    "Helvetica Bold". MATLAB's `×10⁻³` axis multiplier does not exist in
    GR: tick labels are plain decimals (the hand-rolled example figures
    thin ticks to ≤ 5 to compensate). MATLAB pads y-limits to
    tick-aligned "nice" numbers; Plots pads proportionally.
11. **TeX shock names** (`\epsilon^{MonPol}`) in the Primer §9 example are
    rendered as Unicode (`ε^MonPol`) in `examples/figures.jl` — GR
    renders plain strings literally.

### Upstream oddities replicated verbatim (and pinned by tests)

- The **three inconsistent `pick` meanings**: `VARirplot` plots only shock
  `k`; `VARvdplot` plots variables `1:k`; `VARhdplot` plots variables
  `k:nvar`.
- The **opaque band**: `VARirplot.m:77` sets the misspelled `SwatheOpt.trans`
  (real field `transp`), so transparency is never enabled. `SRirplot.m:78`'s
  `SwatheOpt.col` is likewise a no-op; its `cmap(1)`/`'x'` median is drawn
  and then hidden under the opaque patch — both the dead option and the
  buried line are reproduced for order fidelity.
- **`PlotSwathe`'s INF/SUP naming swap**: an `n×2` swathe is transposed and
  row 1 (INF) becomes `upp`, row 2 (SUP) becomes `low`. Harmless for a
  filled band; the Julia fill series carries SUP as `y` and INF as
  `fillrange`, pinned by a test.
- **VD/HD `size` destructuring against the transposed layout**
  (`[nsteps, nvars, nshocks] = size(VD)` with `VD[step, shock, var]`) —
  role-swapped variable names, harmless for square arrays, kept verbatim.
- **`DatesPlot`'s monthly step is the literal `0.0833`**, which makes every
  monthly tick position fractional (`12.0048, 24.0048, …`) and floors on
  label indexing (MATLAB warns); quarterly Q4 starts place ticks beyond the
  data and let `XLim` clip them. All reproduced and tested against MATLAB
  dumps.
- The `Uhligh_Replication` output filename typo (upstream's committed name).

### Not checked

- `SRirplot`/`SRvdplot`/`SRhdplot` have no upstream-rendered reference
  (no toolbox script calls them — even `GO_Uhlig2005.m` hand-rolls its
  figure), so they are exercised by unit tests only, sharing their body
  with the `VAR*` versions.
- The `quality==0` raster look (`-r100`) is not reproduced at all.
- GR font metrics differ across platforms; tests assert object structure
  and file existence, never pixels.

---

## Phase 9 — re-sync against upstream v4.0 (September 2026)

**What happened upstream.** Ambrogio Cesa-Bianchi released **VAR Toolbox
4.0** on 2026-06-27 (`0ed54ea`) and a follow-up commit "Fixed a few minor
bugs" on 2026-08-18 (`36e706a0b6af6a6a901ce7084e5502ab71b75f42`), rewriting
the repository's history and flattening its tree (`VAR/`, `Stats/`, … at the
root; no more `v3dot1/`). The fork now carries that tree as `v4dot0/` (a
git subtree of `upstream/main`), leaving `v3dot1/` — the source of this
port and of every v3.1 fixture — byte-unchanged.

**What v4.0 is.** An API redesign, not a patch release. `VARmodel` takes
`VARopt` as its fourth input and performs identification and bootstrap
inference itself; `VARir`, `VARvd`, `VARhd`, `VARirband`, `VARvdband` no
longer exist (their kernels became `compute_wold`/`compute_IR`/`compute_VD`/
`compute_HD`/`recover_B`); sign-restricted and bootstrap outputs are renamed
(`Bfp`, `IRfp`, `IRbar`, …); `LPmodel` is rewritten around `TREAT`/`CTRL`
with LP-IV; `const = 3` is removed; `VARopt.sr_mod` becomes
`VARopt.inference`; there are new features (moving block bootstrap,
single-pass `sign+iv`, narrative sign restrictions, `exoshock`, `VARlag`)
and a new colour palette. **None of that is ported.** This package keeps
the v3.1 API; a v4-API port would be a separate project.

**What was done instead.** `v4dot0/ChangeLog.md` was read entry by entry
and each item classified: (a) a fix to a computation v3.1 and this port
share → adopted; (b) an API or feature change → not adopted; (c) a fix to
code this port never carried → not applicable. The (a) items are below.
This is the "later, separate, deliberate PR" that D2 reserved for
divergence, and it is validated the same way the original port was: by
golden master against the *fixed* MATLAB code.

### Validation: `phase9.mat`, generated from v4.0

`test/fixtures/gen/gen_phase9.m` drives the **v4.0** tree (`v4dot0/`) — the
only generator that does — on the same inputs as the v3.1 fixtures (it
loads `A`, `N`, `E`, `SW`, `gk_ENDO`, `gk_IV` back out of `phase1..5.mat`),
and records, for every adopted fix that has a numerical output, what v4.0
computes. `test/test_phase9.jl` compares the port against it at
`rtol = 1e-10` (`1e-6` for the ill-conditioned Gertler-Karadi IV block, as
before). Fixes with no numerical output — control flow, guards, rejected
option combinations — are pinned by property tests in the same file.

The v3.1 fixtures were **not** regenerated. Where a test in
`test_phase1..8.jl` used to pin a since-fixed value, it now asserts the
port does *not* reproduce it (with the v3.1 value still read from the
fixture, so the assertion cannot pass vacuously), and points at the Phase 9
test that pins the corrected value. Everything the fixes do not touch is
still compared against v3.1 exactly, which is itself a useful check that
each fix is as narrow as claimed: all four replications (Stock-Watson,
Blanchard-Quah, Uhlig, Gertler-Karadi) still agree with their v3.1 fixtures
at the original tolerances.

### Adopted fixes

| # | where | v3.1 defect (replicated until now) | v4.0 fix, adopted | effect on v3.1 fixtures | pinned by |
|---|---|---|---|---|---|
| 1 | `OLSmodel` | `tprob` and the `bint` critical value used `nobs` degrees of freedom while `sige` divides by `nobs - nvar` | `nobs - nvar` for both | `ols_c*_tprob/bint` no longer match (asserted) | phase9 golden, 3 configurations |
| 2 | `VARmodel` | per-equation `tprob` used `nobse - ncoeff` — lag coefficients only, forgetting deterministics and exogenous regressors; overstated significance in any model with a constant | `nobse - ntotcoeff` (v4.0 "critical" fix) | `*_eq*_tprob` removed from phase 2 goldens | phase9 golden: 5 synthetic, 3 EXOG, Stock-Watson; `const = 3` (kept, see below) checked by formula |
| 3 | `ARDLmodel` | `bint` used `nobse`, `tprob` used the *raw* `nobs`; the two disagreed with each other and with `sige` | `nobse - nvar` for both | `ardl*_tprob/bint` removed from phase 2 goldens | phase9 golden |
| 4 | `CommonSample` | `lo` counted every NaN row outside the leading run (no `break`); empty input raised | `lo` = trailing run; empty in, empty out | `cs_lo` = 3 no longer reproduced (asserted); `cs_out`, `fo` unchanged | phase9 golden + property tests |
| 5 | `VARir`, `ident = "iv"` | second-stage residuals taken as the *last* `length(p)` rows — a row count, not a date selection; wrong pairing whenever the instrument has trailing or interior gaps (reported to upstream by a user in 2023) | logical date mask applied identically to `p`, `q`, `Z` | none — GK2015's instrument is missing only at the start; phase 6 still exact | phase9 golden on GK data with trailing, interior, and both gaps (`Biv`, `IR`, `sigma_b`, first stage); non-vacuity check that mask ≠ shortcut |
| 6 | `VARir`, `shut` | under `recurs = "wold"` the shut variable was zero on impact only — `PSI` is built from the unmodified lag polynomial — so `'wold'` and `'comp'` implemented different counterfactuals | companion recursion whenever `shut != 0` | `ir_short_shut2` no longer reproduced (asserted); `shut = 0` unchanged | phase9 golden, both `recurs` values |
| 7 | `VARhd` | exogenous contribution read only the contemporaneous coefficient; with `nlag_ex > 0` the lags were dropped and `HD.endo` did not reconstruct the data (PORT_SUMMARY §4.1) | forcing term sums over `kk = 0…nlag_ex`, column `kk*nvar_ex + ii` | none — no v3.1 HD fixture has EXOG | phase9 golden, 4 configurations incl. `const = 2` and `nlag < nlag_ex`; reconstruction identity `< 1e-10` (v4.0 achieves `4e-14`) |
| 8 | `VARirband`, `wild` + `iv` | `resid .* (rr*ones(nIV,nvar))` with `rr` `nobs × nIV` is a matrix product: the `k` instrument columns' Rademacher signs were *summed* into the residual weight (support `{-2,0,+2}` for `k = 2`) while each instrument column kept its own sign | one weight per observation for the residual row and every instrument column | none — GK2015 has one instrument; phase 4 and 6 still exact and consume the same draws | property test with two instruments: weights ±1, one per row, shared by both instrument columns; `nobs` (not `nobs·k`) uniforms consumed |
| 9 | `VARirband`, `bs` + `iv` | ran, resampling residual dates independently of the instrument and destroying the identifying pairing (v4.0 measured 55% wrong-signed draws on GK2015) | rejected with an explanatory error | none | `@test_throws`; `bs` under `short`/`long` and `wild` under `iv` still run |
| 10 | `SignRestrictions` | counter incremented *before* the budget test: at most `sr_rot - 1` rotations; `sr_rot = 1` returned `[]` unconditionally, so `SR` cycled to the `sr_draw` abort | budget tested first; exactly `sr_rot` rotations | none — draw sequence identical whenever the restrictions are met within the budget; phase 3, 3b, 6 recorded draws replay exactly | property tests: a pool of exactly `sr_rot` draws suffices and `sr_rot - 1` does not; `sr_rot = 1` returns a valid `B` |
| 11 | `SR`, `sr_mod = 1` | posterior draw replaced `Ft`, `F`, `Fcomp`, `sigma` but not `resid`, so `VARhd` used point-estimate innovations with drawn dynamics | `resid = Y - X*Ft_draw` per draw | none — `Ball`, `IR*`, `VD*` depend only on drawn `(F, sigma)`; Uhlig (phase 6) still exact | reconstruction identity on every draw's `HD` |
| 12 | `SR`, draw index | `SRout.IR/VD/HD` were computed from the accepted draw *after* the one `SRout.B` came from (the port's Phase 3 finding); `sel == ndraws` crashed | v4.0 reads `draw(sel-1)` — upstream adopted the port's finding | phase 3 `SR_IR/VD/HD` goldens now pass `fix_draw_index = false` explicitly | default now corresponds to `B`; both mappings tested; bands identical either way |
| 13 | `LPmodel`, `LAGS` absent | deterministics were built only inside `VARmakexy(LAGS, …)`, so with no `LAGS` the projection had no intercept although `ntotcoeff` counted one | deterministic block always built | `lp3_*` (v3.1's no-intercept regression) no longer reproduced by default; recovered exactly with `const_ = 0` (asserted) | phase9 golden on the same trimmed sample (`IR`, `beta`, design matrix) for `const_ = 1, 2` |
| 14 | `MovAvgCent`, `MovCorrCent` | `nobs <= 2·window` gave an empty loop and a silently all-NaN result | explicit error | none | `@test_throws`; MATLAB v4.0 error recorded in the fixture |
| 15 | `PairCorr` | logs taken unguarded (a literal Julia port throws `DomainError` on a negative level) | warn and skip the log differences; column-wise NaN blanking | none | phase9 golden incl. the degenerate value v4.0 returns, `(0-1)/(n-1)`, which comes from its `sum(…,'omitnan')` (see note) |
| 16 | `DatesPlot`, monthly | literal `0.0833` step accumulated drift: fractional tick positions (12.0048, …) that MATLAB floored with a warning | exact `1/12` arithmetic, `round`-based month parsing | phase 8 case 4 rewritten | phase9: MATLAB v4.0's actual axis ticks, labels and limits for four start/length combinations |

Two side-findings while doing this:

- **`_corrmat` forced the diagonal to 1.** Julia's `cor(x, x)` short-circuits
  to `1.0` even for an all-NaN `x`, whereas MATLAB's `corrcoef` gives NaN
  on the diagonal for a column containing NaN. Only PairCorr's degenerate
  path exposed it (every other caller discards the diagonal); fixed to match
  `corrcoef`.
- **`nansum` vs `sum(…,'omitnan')`.** v4.0 deleted `Auxiliary/nansum.m` and
  uses the built-in; the two differ only for an all-NaN slice (NaN vs 0).
  `PairCorr` now uses the built-in semantics, so it reproduces v4.0's odd
  `-1/(n-1)` in the non-positive-levels case. This package's exported
  `nansum` keeps the `Auxiliary/` semantics (and its phase 1 fixture).

### Deliberately not adopted

- **The v4.0 API redesign**, in full (see "What v4.0 is"). This includes
  `VARopt.inference` replacing `sr_mod`, the `Bfp/IRfp/IRbar` renames,
  `HDbar/HDinf/HDsup` as full structs, `VARopt.exoshock`, `VARopt.IV` (the
  instrument stays on `VAR.IV` here), and the removal of
  `VARopt.datesnum/datestxt/datestype`.
- **New features:** moving block bootstrap (`method = 'mbb'`, with
  `mbb_blocksize`), single-pass `ident = 'sign+iv'` and its
  `whereToStart`/`sigma` fixes (the port's two-stage sequence via `Biv` is
  unchanged), narrative restrictions (`R.narr_sign`, `R.narr_dom`),
  `recover_B`'s `complete_B` (full-rank `B` under `iv`/`exog`, which is what
  lets v4.0 compute VD/HD under `iv`; `VARvd`/`VARhd` still reject `iv` and
  `exog` here as in v3.1), LP-IV and the LP joint Wald test, `VARlag`.
  `'mbb'` is the natural next addition, since it is upstream's recommended
  alternative to the now-rejected `bs` + `iv`.
- **`const = 3` removal.** Upstream removed it because `OLSmodel.m` and
  `build_LAGplus.m` disagreed with `VARmakexy.m` about what `3` meant. In
  this port the `VARmodel`/`VARhd`/`VARirband` path for `const = 3`
  (constant, trend, trend²) is self-consistent and fixture-tested, so it is
  kept; `OLSmodel(y, x, 3)` still raises as before.
- **`SR`'s budget accounting.** v4.0 `SR.m` now advances its `sr_draw`
  counter by the number of rotations `SignRestrictions` attempted
  (`tt += n_rot`) and reports `accept_rate`/`ndraws_tried`. That redefines
  `sr_draw` from "calls" to "rotations" (with the default `sr_rot = 500`,
  the same `sr_draw = 100000` now allows 200 exhausted calls instead of
  100,000) and is a semantic change rather than a fix; `sr_draw` keeps its
  v3.1 meaning here.
- **IV sign normalisation.** v4.0 `recover_B.m` multiplies `Biv` by
  `sign(FirstStage.beta(2))`, so a positive shock is one that raises the
  instrument. This is not in `ChangeLog.md`. It is a convention change, not
  a fix, and is not adopted; `gen_phase9.m` records the sign (`+1` for
  every Gertler-Karadi case) so the IV comparison is about alignment only.
  Worth raising upstream as an undocumented behaviour change.
- **`LPmodel` bands and the `bstd_HW` mislabelling.** v4.0's rewrite uses
  Newey-West errors with bandwidth `h-1` for the bands and stores both
  error types correctly. The port still has v3.1's White bands and exposes
  the swapped field alongside `bstd_White` (Phase 5). Changing the bands is
  a methodological change bundled with the LP-IV rewrite; deferred.
- **v4.0 changes to code this port never carried:** `VARlag` (four fixes),
  `adf`, `ztcrit`, `Auxiliary/ols.m`, `datatreat`, `SummStats`,
  `PairCorrUnbalanced`, `PlotStatesShaded`, `LegPlot`, `PlotSwathe`'s
  `'opengl'`, `cmap`'s palette and entry 3, `VARprint`, the Primer and
  replication scripts, the handbook.
- **Two `ChangeLog.md` items that do not apply to v3.1:** the
  `compute_HD` "`HDexo_big` not reset between exogenous variables" fix
  (in `VARhd.m` 3.1 column 1 of that array is never written and the
  recursion overwrites every column before reading it, so there was no
  contamination; the port already allocated per variable) and the
  `VARhdplot` "wrong slice dimension" fix (v3.1's plotter and the Phase 8
  port index `HD.shock(:,:,ii)` correctly).

### Open upstream items the port still shares

From the "not addressed" list in v4.0's 2026-08-16 entry, those that touch
ported code: no stability screen on posterior draws in `SR` (item 7);
greedy sign-column matching without backtracking in `SignRestrictions`
(10); `dy - ds > 1` accepted silently (11); no `else` for an unrecognised
`recurs` in the IR recursion — the response stays zero from horizon 2 (17);
no attempt cap in the bootstrap when `maxEig >= 0.9999` keeps rejecting
(22); `nlag_ex > nlag` inconsistently defined (23); `tdis_prb`'s clamp
assumes a column vector (26); `VAR.Fp`'s third dimension follows `nsteps`,
not `nlag` (28, noted in Phase 3 here).

### Repository mechanics

`PROVENANCE.md` records the v4.0 commit; `MANIFEST.toml` carries a separate
`source_commit_v4dot0`; `gen_phase9.m` is the only generator reading
`v4dot0/`. The fork's `CLAUDE.md` documents the subtree and the merge
command for future upstream syncs.

## Phase 10 — code-level audit against v4.0 (December 2026)

Upstream had not moved since `36e706a`. Phase 9 worked from
`ChangeLog.md`; this phase diffed the v3.1 and v4.0 *code* for every shared
computation and checked the port against both. It found v4.0 changes Phase 9
had missed or misclassified, and some defects of the port's own. Reference
output is `phase10.mat`, generated from v4.0 by `gen/gen_phase10.m` (MATLAB
R2025b); tests are in `test/test_phase10.jl`.

### Adopted from v4.0

| where | before | now |
|---|---|---|
| `SignRestrictions`/`SR` after an IV stage | rotated `sigma_b` (instrument subsample), so `B*B' != sigma`, FEVDs did not sum to 100, and under `sr_mod = 1` the drawn `sigma` never reached `B`. Phase 9 declined this as part of single-pass `sign+iv`, but the two-stage path runs the same lines | rotates `sigma`; `C\\Biv` normalised; column 1 proportional to `Biv` |
| `VARir`, `ident = "exog"` | raw coefficient (one-unit shock), although `impact = 0` is documented as one s.d. | times the s.d. of the exogenous series (not in `ChangeLog.md`) |
| `SignRestrictions` called directly, `sr_hor > 1` | checked responses under the caller's `ident` | checks the rotation itself |
| `OLSmodel` | `tprob = 0` for an infinite t-statistic | all-`NaN` `tprob` if any t-statistic is non-finite |
| `LPmodel`, multi-column `S` | `ntotcoeff` counted unused columns | counts the one used |
| `CorrTable` | exactly-zero upper-triangle entries kept; diagonal forced to 1 | whole upper triangle `NaN`; undefined diagonal `NaN` |
| `censor` | any `pct` | `pct` in (0, 50) |
| `VARirplot`/`VARvdplot` super-titles | ignored at the default `quality`; shock labelled from `vnames`; VD panel letter from the last panel | shown; `snames`; "a" |
| `VARhdplot` line label | "Data", though it is the sum of the shock contributions | "Data (adj.)" |

### Fixed here, not upstream

- **`nlag_ex > nlag`.** `VARhd`'s trend started at 1 although the sample
  starts `nlag_ex - nlag` rows later, so `HD.endo` missed the data;
  `ident = "iv"` and both band functions raised a dimension mismatch. All
  now follow the estimation sample. Results for `nlag_ex <= nlag` are
  unchanged. `HD` arrays still have `nobs + nlag` rows (as v4.0), so with
  `nlag_ex > nlag` row `t` is date `t + nlag_ex - nlag`.
- **`OLSmodel`/`LPmodel` with no residual degrees of freedom** raised inside
  `beta_inv` after Phase 9; `tprob` and `bint` are now `NaN`. v4.0 raises.
- **`SR(...; src = DrawSource(rng = r))`** drew the posterior from the global
  RNG, so a seeded run was not reproducible.
- **`AreaPlot!`** turned `NaN` padding into zeros (`NaN * false == 0.0` in
  Julia), drawing a false ramp before the first observation.
- **`DatesPlot!`** raised on samples too short for the requested ticks.

### Known and left as is

- v4.0 accepts `SIGN` with fewer than `nvar - 1` columns after an IV stage,
  but can then return a repeated column: with a 4x1 `SIGN` on the
  Gertler-Karadi data, 132 of 200 seeds gave a singular `B`. The port rejects it;
  pad `SIGN` with zero columns.
- `shut`: the shut variable's impact still feeds the other variables from
  horizon 2 (v3.1 and v4.0).
- `ident = "exog"` with `nlag_ex > 0`: the direct effect of the lagged
  exogenous terms is not in the response (v3.1 and v4.0).
- `LPmodel` without `LAGS` uses the full sample; v4.0 drops `nlag` rows.
- `CorrTable(x)` with missing data deletes listwise, as upstream documents
  but does not do.
- Correction to Phase 9's open items: `dy - ds > 1` is not accepted
  silently here; it raises `DimensionMismatch`.

## What remains

Stated plainly rather than left implicit.

| item | size | why deferred |
|---|---|---|
| `Figure/` leftovers — `BarPlot`, `PlotLine` + `PlotLineOption`, `PlotStatesShaded`, `pantone`, `LegPlot`, `cmap`'s parula tail | 6 files | The plotting layer itself landed in Phase 8 as `ext/VARToolboxPlotsExt`. These remainders are used by no toolbox figure; `PlotLine` is broken upstream (calls `FigFontOption`, which exists nowhere in the repo). |
| Print layer — `VARprint`, `OLSprint`, `ARDLprint`, `TabPrint`, `mprint`, `roundnum2cell` | ~900 lines | Display-only. Produces formatted text tables; no number any downstream calculation consumes. `mprint` alone is 298 lines of format-string handling. |
| `SummStats` + `adf` + `ztcrit` | ~340 lines | Needs an augmented Dickey-Fuller implementation with a hardcoded critical-value table, plus `skewness`/`kurtosis`. Independent of the VAR pipeline. |
| `Stats/*Unbalanced`, `CrossWeightAverage` | ~400 lines | Alternative NaN-handling paths over statistics already ported. |
| `Auxiliary/` odds and ends — `winsor`, `roundn`, `tdiff`, `XoX`, `datatreat`, `cell2num`, `NoSpace`, `m2tex`, `ws2struct`, `clearex`, `SupTitle`, `rgb`, `hatchfill2` | — | Either plotting-layer (deferred with `Figure/`) or unreferenced by the core call graph. |

Everything the VAR pipeline itself depends on is ported and validated.

### Coverage gaps within what *is* ported

- The `maxEig >= 0.9999` resample-and-retry branch in `VARirband`/
  `VARvdband` is never deliberately triggered by a fixture.
- `VARvdband` is not tested with an exogenous variable (`VARhd` with
  lagged exogenous variables is, since Phase 9).
- `LPmodel` is not tested with a multi-column `S`.
- `VARdrawpost`'s sampling path is checked only for shape and symmetry;
  its distributional correctness is not asserted (the deterministic
  computation downstream of the draw *is* validated exactly, by injection).
