# Text Single-Line — Centerline Extraction for UG/NX Text Outlines

[简体中文](README.md) | English

Turn selected **double-line text outlines** (outer loops + inner holes) in Siemens UG/NX into **single-line centerlines** ready for single-pass engraving. Benchmarked against WENTAI's *Convert to Single Line* ("变为单线"). Verified on **Siemens Designcenter NX 2512 (DC 2512)**; current version **v3.23c**.


![Chinese character centerline extraction](docs/hanzi_batch.png)
![Open stroke recovery before / after](docs/open_stroke_recovery.png)

This is an open community project. The main algorithm works, but **several concrete bugs and edge cases remain for Chinese characters** (see [Known Issues](#known-issues)). Issues, pull requests, WENTAI reference samples and criterion improvements are all welcome.

---

## Contents

- [Why this exists](#why-this-exists)
- [Core principle and hard constraints](#core-principle-and-hard-constraints)
- [Quick start](#quick-start)
- [Sampling rules (important)](#sampling-rules-important)
- [Pipeline and key parameters](#pipeline-and-key-parameters)
- [Verification and regression](#verification-and-regression)
- [Known issues](#known-issues)
- [How to contribute](#how-to-contribute)
- [Repository layout](#repository-layout)
- [Version history](#version-history)
- [License and credits](#license-and-credits)

---

## Why this exists

In NX CAM engraving, the **Text** feature (`Insert → Curve → Text`) is far more convenient for layout than **Annotations**: alignment, character spacing, multi-line placement and positioning are all parametric. But Text produces **outline (double-line) geometry**, which cannot be used directly for single-pass engraving.

NX's single-line fonts only work in **Annotations**, not in the Text feature. The one single-line font available in Text is often not the glyph shape the job requires. So there is no native way in NX to keep a desired outline typeface *and* its Text layout while obtaining an engraving centerline.

**This project's request to Siemens is not "add more single-line fonts" — it is "extract the centerline from any outline text inside the Text feature".** The working plugin in this repository is a runnable reference implementation of that capability.

---

## Core principle and hard constraints

**Principle**: no font recognition, no font library, no rasterization, no image skeletonization. Outlines are treated as pure geometry: a **Medial Axis Transform (MAT) + Scale Axis Transform (SAT)** produces the skeleton, followed by height-normalized post-processing criteria, and finally one NX `Polyline` object per chain.

**Hard constraints adopted from day one** (please respect them when modifying code):

1. No pre-made single-line font library (must handle arbitrary user outlines in NX)
2. No rasterization / thinning (accuracy independent of text height, output directly usable as toolpaths)
3. No screenshot-based visual fitting and no glyph-specific hardcoding (criteria must be general geometric rules)
4. **Better to keep one extra chain than to wrongly delete real geometry** — the first rule, learned through repeated painful regressions
5. Every criterion normalized by glyph height `gh`, so changing text size never requires retuning

**Core dependency**: [flo-mat 5.0.7](https://github.com/flo-mat/flo-mat) (MIT), bundled offline in `payload/engine/assets/package/`, together with a bundled Node.js v22.23.4 runtime (`payload/engine/bin/node.exe`). **No internet connection, Node.js installation or third-party Python packages are required on the target machine.**

---

## Quick start

### Install

1. Download or clone this repository anywhere (a USB drive is fine; C: drive is not required)
2. Double-click `安装.bat` (`install.bat`). If it flashes and closes, right-click → *Run as administrator*, or open `cmd` in the folder and run it
3. The installer automatically:
   - Locates UG/NX (environment variables → registry → common paths on each drive; prompts for a path if not found)
   - Copies `payload` to `%LOCALAPPDATA%\TextSingleLine\V3.22` (installed as a copy, so the USB drive can be removed)
   - Appends the NX plugin directory setting and environment variable (**never overwrites** existing plugin directories)
   - Creates a desktop shortcut `TextSingleLine NX`
4. **Fully close and reopen NX** (NX reads plugin configuration only at startup). The menu `文本单线 → 一键转单线` and the same right-click entry will appear.

### Use

1. Select closed double-line text outlines in NX (outer loop + inner holes)
2. Click `文本单线 → 一键转单线` in the menu, or `一键转单线` in the context menu
3. The plugin exports a temporary DXF → runs the offline geometry kernel → creates single-line Polylines in NX (one chain = one object, selectable stroke by stroke)

### Verify the installation

Check the log at `%LOCALAPPDATA%\TextSingleLine\V3.22\wt_singleline.log`:

```text
ENGINE_VERSION=FLO-MAT-v3.23c ...
SAMPLE closed=N open_skipped=M
DONE segments=... (source lines=...)
TRACK cleanup tags=... polylines=... points≈...
```

The runner version should be `FLO-MAT-RUNNER-v3.17`. An older version or "version not reported" means NX loaded stale code — **NX is a long-running process; restart NX or reload the plugin after editing scripts**.

If `open_skipped=M` with `M>0`, the input contains open curve strokes; v3.23c attempts to recover them and logs `OPEN_RECOVERY: 补回 X 条开放笔画单线`.

### Uninstall

Double-click `卸载.bat` (`uninstall.bat`) to restore plugin configuration and remove the desktop shortcut, then restart NX. Other plugins and this repository's files are untouched.

---

## Sampling rules (important)

This is the most easily overlooked step and the one that affects results the most. Code: `_sample_spline_exact()` and `sample_curve()` in `payload/application/wt_singleline.py`.

### 1. NX curve → outline point list (4-level fallback)

| Priority | Method | Rule |
|---|---|---|
| 1 | **Exact spline evaluation** (preferred) | NX Text curves are splines; `Get3DPoles()` returns **control poles, which are not on the curve** and would deform the outline. Instead read `GetPoles()` / `GetKnots()` / `Order` and evaluate with the de Boor algorithm over `[knots[p], knots[n+1]]` (`p=order-1`, `n=poles-1`). Sampling density `count = max(96, min(n*10, 1500))`, adaptive to control point count with a cap for large files |
| 2 | Zero-argument point method probing | Probe `GetDefiningPoints` / `Get3DPoles` / `GetPoints` / `GetLocations` / `GetGeometry`; accept the first method returning ≥2 points |
| 3 | `Polyline.GetPoints()` | Take defining points directly for polylines |
| 4 | UF parameter-domain evaluation / line endpoints | Read `ask_curve_parms`, then `evaluate_curve` uniformly at `count=64`; final fallback is `StartPoint` / `EndPoint` |

### 2. Closed-loop test (decides whether a curve enters the medial axis kernel)

Checked in order:

1. NXOpen `curve.Closed`
2. UF `uf.Curve.ask_curve_closed(tag)`
3. First-to-last point distance `< 1e-6`

**Closed contours** (≥3 points) go to `jd_medial.group_glyphs` for outer/hole grouping, then to the kernel.
**Open curves** were previously all skipped (to avoid picking up previous single lines or construction lines spanning multiple letters). **Since v3.23c they are collected in `open_strokes` first, then filtered and recovered after the kernel finishes** — see [Known Issue #1](#1-fixed-but-criterion-still-improvable-open-curve-strokes-silently-dropped--v323c).

### 3. Contour grouping

`group_glyphs()` in `payload/engine/jd_medial.py` uses shapely **containment** to build `{outer, holes}`: fully contained loops are holes (e.g. `日/回/8/O`); merely touching/overlapping loops remain separate glyphs. Multi-line text and glyphs with holes are therefore processed independently.

### 4. Medial axis sampling and chain building

`payload/engine/jd_mat.py` + `payload/engine/assets/mat_runner.js`:

- Each glyph is assembled into Bezier loop paths → `findMats()` → `toScaleAxis(m, 1.3)` for SAT pruning
- Every MAT edge Bezier is uniformly sampled at **`SAMPLES = 16`** points
- Deduplicate at `1e-5` coordinate precision, build the graph (vertices/edges/adjacency), chain degree-2 vertices, and split at branch points (degree ≠ 2)
- Remove very short non-junction hanging spurs: length `< 0.07gh` and ≤20 points
- `weldJunctions` merges collinear crossings (angle near 180°, `cos < -0.72`); clusters nearby junctions `< 0.15gh`

### 5. RDP decimation before creating NX geometry

One chain creates one NX `Polyline`. Every Polyline defining point is an individual NX Point smart object, so excessive point counts slow NX down. Ramer–Douglas–Peucker decimation is applied first:

```text
DECIM_TOL = max(0.002, 0.005 × glyph_height)     # always 0.5% of glyph height, floor 0.002 mm
```

Glyph height is the y-span of all kernel output chain points. At 10 mm height `tol = 0.05 mm` (identical to the previously verified version); 1 mm text keeps detail, and 100 mm text does not inflate point counts.

### 6. Open stroke recovery rules (v3.23c)

For each skipped open curve, take its centerline and filter by height-normalized criteria:

| Condition | Action |
|---|---|
| Span `> 2.2 × gh` | Construction line spanning the whole text → skip |
| Span `< 0.04 × gh` | Noise → skip |
| >60% of recovered centerline overlaps existing single lines | Previous single line → skip |
| Otherwise | Missing stroke → add centerline to output |

**Additive only**: kernel output is never modified; if the recovery function fails, it only logs and leaves the original result intact.

---

## Pipeline and key parameters

```text
NX selected outlines
  → sample_curve + closed test                   (wt_singleline.py)
  → group_glyphs (outer / holes)                 (jd_medial.py)
  → findMats + toScaleAxis(1.3)                  (flo-mat / mat_runner.js)
  → buildChains / weldJunctions                  (mat_runner.js)
  → post-processing a–e                          (mat_runner.js)
  → open stroke recovery                         (jd_open_recovery.py, v3.23c)
  → RDP decimation + one Polyline per chain      (wt_singleline.py)
```

The post-processing order **must not be rearranged** (end of `payload/engine/assets/mat_runner.js`):

| Step | Function | Purpose and key thresholds (all normalized by glyph height `gh`) |
|---|---|---|
| a | `retractOutlineHuggingEnds` | Retract outline-hugging tips: end closer than `<0.02gh` retracts to `≥0.04gh`, cap `0.15gh` |
| b | `addDetachedDots` | Add short vertical stroke for detached dots (i/j): hole y fully separated from outer loop, w/h `<0.3gh`; additive only |
| c | `removeDuplicateSpan` | Delete true duplicates: short chain `<0.15gh` with both ends `<0.03gh` from a longer host chain, and snap adjacent endpoints to host |
| d | `retractOvershootTails` | Trim overshooting acute-angle tails (K/k/x): end `<0.048gh` from outline, direction `|dx|/|dy|>0.8`, cap `0.34gh` |
| e | `snapNearEndpoints` | Weld near endpoints (lowercase x): endpoints `<0.025gh` apart shared by ≥2 chains are clustered to centroid |

A retired function `removeHubShortLinks` (early attempt to delete "short links into hubs") **mistakenly deleted real geometry** in X/Q and must **never be re-enabled**.

**Alignment with the WENTAI reference**: built-in 62-character reference (A–Z/a–z/0–9), 142 output chains; for the vast majority of characters, one-way Hausdorff distance is `< 0.02` glyph height. The `J` flagged by the diagnostic tool is a false positive caused by its coarse x-column splitting (noted in the diagnostics README).

**Verified in NX Text feature**: tested on DC 2512 inside the native **Text** feature with SimHei (Heiti), 10 mm glyph height — uppercase/lowercase Latin letters and digits extract cleanly. This matches the 62-character reference baseline, confirming the full sampling → grouping → medial axis → chain pipeline works inside the real Text feature. Chinese characters, serif fonts and extreme glyph heights remain in the [Known Issues](#known-issues) scope.

---

## Verification and regression

**Running the regression after any change is mandatory.**

```bash
cd payload/diagnostics
python diagnose.py
```

Expected: bundled Node path resolves, `FLO-MAT-RUNNER-v3.17`, **142 chains** output. No need to install shapely / ezdxf / numpy — it uses the bundled engine and bundled `node.exe`.

With arguments you can test your own outlines:

```bash
python diagnose.py my_outline.dxf
python diagnose.py my_outline.dxf my_reference.dxf
python diagnose.py my_outline.dxf --engine D:\xxx\engine
```

**How to judge "correct"** (never by Hausdorff distance alone):

- Consider chain count, per-character endpoint coordinates, intersections, closedness, and visual inspection inside NX together
- A smaller Hausdorff distance does **not** mean better: deleting a real stroke leaves the remaining lines close to the reference while destroying topology
- Change **one threshold or one function at a time**, then immediately regress to confirm "target glyph improved + zero regression elsewhere"
- If any character loses a stroke, revert immediately

See `payload/diagnostics/README.txt` for diagnostic usage and troubleshooting, and `文本单线_原理与排错说明.txt` for the full "symptom → pipeline stage" mapping (Chinese).

---

## Known issues

These are real, open problems that **need community help**, ordered by priority. Each includes a starting point.

### 1. Fixed, but criterion still improvable: open curve strokes silently dropped (v3.23c)

- **Symptom**: Some Chinese characters (e.g. 「永」) had dots, vertical hooks and left-falling strokes but no horizontal, rising or right-falling strokes.
- **Root cause**: `wt_singleline.py:734-736` and `jd_mat.py:71-72` sent only `closed=True` contours to the kernel and skipped every open curve. The intent was to filter out previous single lines and construction lines, but it also dropped genuine open strokes. The 62-character Latin reference is all closed contours, so this could never be detected by the regression set.
- **Current state**: v3.23c recovers them via `jd_open_recovery.py`, but the thresholds (span threshold, 60% overlap) are empirical. Cases such as "an open curve is half of a ribbon outline" or "two curves only close together" can still recover crooked or missing lines.
- **Improvement ideas**: robustly distinguish an open single stroke from an open side of a ribbon outline; recover the centerline using local width / normal pairing; build a Chinese open-stroke test set.

### 2. Distorted centerlines when strokes fuse into one connected region at the outline level

- **Symptom**: If `open_skipped=0` (all inputs are closed contours) yet a character is still incomplete, this is usually the cause.
- **Root cause**: After multiple strokes overlap and fuse into one connected polygon, the medial axis follows the "locally widest" path at junctions, so slender cantilever branches can be swallowed or turn into diagonal lines. System fonts (SimSun / SimHei / KaiTi) draw 「永」 as separate closed contours, so it works there — the difference is how the outlines are connected.
- **Improvement ideas**: detect slender protruding arms / split strokes before computing the medial axis, or restore swallowed cantilevers from local width afterwards. Must respect "additive only".

### 3. Tiny diamond artifact inside the Chinese character 「国」

- **Symptom**: Inside SimHei 「国」, the dot of 「玉」 becomes a small diamond loop from SAT, while WENTAI normally outputs a short line segment for a dot (like the dot of i/j).
- **Why it is not simply deleted**: isolation tests showed that deleting by "closed + small size" also damages legitimate structural loops in 「回/问/品/O」, and no WENTAI Chinese reference exists yet to confirm the standard output. To avoid deleting real geometry, this is **logged only, not modified**.
- **Improvement ideas**: first obtain WENTAI Chinese references, then design a criterion based on geometric features of dot outlines (aspect ratio, area, relation to the outer loop) rather than size alone.

### 4. No Chinese character reference baseline

- The only ground truth is the 62 Latin characters exported from WENTAI. Every threshold was derived from A–Z; Chinese characters (horizontal/vertical/falling strokes, many enclosed boxes, dense crossings) have not been calibrated at the same level.
- **Most wanted contribution**: export a batch of common Chinese characters (e.g. 永 字 中 国 日 目 田 木 米 十 大 朋 林 品 晶 鑫) from WENTAI *Convert to Single Line* as paired outline + single-line DXF references, place them in `payload/diagnostics/`, and add a comparison script. With Chinese references, issues #2 and #3 become solvable with evidence.

### 5. Other known boundaries

| Issue | Notes |
|---|---|
| Serif fonts / extremely thin horizontal strokes | Thresholds calibrated for Heiti (sans-serif) style; validate on a small sample and fine-tune for SimSun-like fonts |
| `diagnose.py` x-column splitting | False positives on a few characters (J, 0/O); coarse screening only, never proof of a missing stroke |
| NX long-running process | After editing scripts, restart NX or reload the plugin, otherwise stale in-memory code keeps running |
| NX version compatibility | Verified on DC 2512; scripts target Python 3, no guarantee for legacy NX10/11 Python environments |
| `mat_runner_debug.js` | Step-by-step debug copy, not loaded by the kernel; kept as troubleshooting evidence only |

---

## How to contribute

1. **Read the rules first**: sections 4, 6, 9 and 10 of `文本单线_原理与排错说明.txt`, plus [Verification and regression](#verification-and-regression) above.
2. **Run the baseline first**: `cd payload/diagnostics && python diagnose.py`, confirm 142 chains.
3. **Change one thing at a time**: one threshold or one function, regress immediately, verify target glyph improved with zero regression elsewhere.
4. **Never delete real geometry**: keeping an extra chain is always preferable to deleting a short chain for a "cleaner look" (X/Q/R/g/8 have all been burned by this).
5. **Back up before editing**: keep a copy of the original file for rollback.
6. **When filing an Issue, include**:
   - `ENGINE_VERSION`, `SAMPLE closed=N open_skipped=M`, and `OPEN_RECOVERY` lines from the NX log
   - The input outline DXF for that character (each run saves `last_input.dxf`) and the expected result
   - Ideally, the WENTAI *Convert to Single Line* output for comparison
7. **When filing a PR, include**: which file changed, why, and regression results (chain count + per-character comparison + screenshots where useful).

See `.github/ISSUE_TEMPLATE/` for templates and `CONTRIBUTING.md` for contribution guidelines (Chinese).

---

## Repository layout

```text
.
├── 安装.bat / 卸载.bat / install.ps1 / uninstall.ps1   Install / uninstall
├── README_使用说明.txt                                Shortest user manual (Chinese)
├── 包内文件说明.txt                                    Role of every bundled file (Chinese)
├── 文本单线_原理与排错说明.txt                          Principle, pitfalls, symptom→stage table (Chinese)
├── 借鉴改良说明_20261218.txt                            Open-source survey and decimation improvement log
├── 抽线不全_根因与修复_20261218.txt                      v3.23c root-cause and fix notes
├── CONTRIBUTING.md                                    Contribution guidelines (Chinese)
└── payload/                                           Contents copied to the local machine on install
    ├── application/
    │   ├── wt_singleline.py                           Main script (v3.23c)
    │   ├── jd_open_recovery.py                        Open stroke recovery (new in v3.23c)
    │   └── wt_singleline_about.py                     About dialog
    ├── startup/*.men                                  NX menu definitions
    ├── engine/
    │   ├── jd_mat.py                                  Python kernel entry (SAT_SCALE=1.3, SAMPLES=16)
    │   ├── jd_medial.py                               Contour grouping + legacy fallback
    │   ├── bin/node.exe                               Bundled Node v22.23.4
    │   └── assets/
    │       ├── mat_runner.js                          Algorithm body and all post-processing criteria
    │       └── package/                               flo-mat 5.0.7 offline dependencies
    └── diagnostics/
        ├── diagnose.py                                Self-contained diagnostic and reference comparison
        ├── 金样_文泰62字单线.dxf                         WENTAI 62-character single-line reference
        └── 输入轮廓_黑体62字.dxf                         Matching input outlines (10 mm glyph height)
```

> Note: `文本单线_原理与排错说明.txt` was written at v3.22, where NX decimation tolerance was an absolute 0.05 mm. Since v3.23b it is `max(0.002, 0.005 × glyph height)`. This README and the code take precedence.

---

## Version history

| Version | Main change |
|---|---|
| Milestone A | Established the WENTAI 62-character reference baseline |
| Milestone B | Per-segment line output, no Polyline merging |
| Milestone C | One Polyline per chain; individual strokes selectable in NX |
| v3.15 | `removeDuplicateSpan`: X center double line, Q tail fork deduplication |
| v3.16 | `retractOvershootTails`: K/k/x overshoot trimming |
| v3.17 | `snapNearEndpoints`: lowercase x lower-left hook aligned to reference (current runner version) |
| v3.18–v3.21 | Stability and decimation transition |
| v3.22 | Orphan Point pair cleanup (fixes Unknown Hard Error) + no-install full package |
| v3.23 | DC 2512 selection API fix (`SelectionManager.GetNumSelectedObjects` / `GetSelectedTaggedObject`) |
| v3.23b | Height-normalized NX decimation `max(0.002, 0.005 × glyph height)` |
| **v3.23c** | Open curve stroke recovery (`jd_open_recovery.py`), fixing incomplete Chinese character centerlines |

---

## License and credits

- Project code: [MIT License](LICENSE).
- Geometry kernel [flo-mat 5.0.7](https://github.com/flo-mat/flo-mat) is MIT licensed, redistributed offline with this package; copyright belongs to its authors.
- `payload/diagnostics/金样_文泰62字单线.dxf` was exported with WENTAI during development solely for internal algorithm verification and regression; it is not distributed as a commercial font library.
- Thanks to everyone willing to help make Chinese single-line centerline extraction accurate.
