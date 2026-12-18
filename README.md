# MRI simulator: from magnetisation to image

**Try the tool:** https://valentin-auger-laboratoire.github.io/portfolio/outils/irm/

> Teaching tool: 2D slice, uniform coil, perfect pulses, no diffusion or parallel imaging. Oedema and haematoma values are illustrative. **Not medical imaging software.**

## The idea
An MRI scanner does not take a picture: it **measures a radio signal** and **computes** the image. This simulator rebuilds the whole chain, in plain JavaScript with no library, with one rule: **everything displayed is computed from physics, and every computation is checked against a known result.** No artefact is drawn: they appear by themselves when a setting changes, because their cause is simulated.

## The simulated chain
1. **Magnetisation** (Bloch equations, solved exactly)
   - A pulse is a rotation; between two pulses, Mz recovers towards M0 with T1 and Mxy decays with T2.
   - The TR is repeated until **steady state**, then the signal is read at each echo.
   - Sequences: **spin echo**, **turbo spin echo** (train of CPMG 180° pulses), spoiled **gradient echo**, **inversion recovery** (FLAIR, STIR, T1 inversion).
   - T2*: spin packets spread according to a Lorentzian law (inhomogeneity R2'); the spin echo rephases them at time TE, the gradient echo does not.
2. **k-space** (exact signal)
   - The virtual patient is made of nested ellipses. The Fourier transform of an ellipse is known exactly (Bessel function J1): each sample is the signal the coil would measure.
   - During readout: T2* decay, fat's own frequency (−3.5 ppm, i.e. −224 Hz at 1.5 T).
   - In turbo spin echo, each line is acquired at **its own** echo (effective TE at the centre).
   - ×2 readout oversampling, like a real scanner's receiver.
3. **Reconstruction**
   - Hand-written 2D FFT.
   - Partial Fourier: zero filling or **Hermitian symmetry**.
   - Optional Hamming filter.
4. **Noise and scan time**
   - Thermal noise added in k-space.
   - Signal-to-noise ratio ∝ voxel volume × √(rows × columns × averages / bandwidth).
   - Duration = TR × rows × averages / turbo factor.

## Artefacts, and what causes them
| Artefact | Simulated cause |
|---|---|
| Wrap-around | field of view too small in the phase direction (in readout, oversampling prevents it) |
| Chemical shift | fat shifted by 224 / (bandwidth per pixel) pixels in readout |
| Opposed phase | water and fat in opposition at TE = 2.24 ms: black outline at interfaces |
| Motion | patient translation between two lines → phase error → ghosts, at N·TR/period pixels for breathing |
| Gibbs ringing | truncated k-space → oscillations of about 9 % at edges |
| Metal | field of a magnetised sphere in 1/r³ (titanium, stainless steel) → readout distortion and intravoxel dephasing, bigger hole in gradient echo |

With metal, the signal is integrated on a **fine grid**: each small element is shifted by Δf / (bandwidth per pixel) pixels and keeps its phase 2π·Δf·(TE − tr). This engine is checked against the exact engine.

## The five tabs
- **The image**: image, k-space, virtual patient, animated acquisition (lines arrive in the real order), "measured on the image / predicted by Bloch" table.
- **Magnetisation**: the protons of one voxel in 3D, the sequence timing diagram, Mz and |Mxy| over one TR.
- **Contrast**: signal versus TR, TE, TI or flip angle; a click changes the setting.
- **CT or MRI?**: the same patient seen by CT (computed by the [CT simulator](https://github.com/Valentin-Auger-Laboratoire/scanner-tomographie)) and by MRI in T1, T2 and FLAIR.
- **Checks**: 14 checks recomputed live in the browser.

## Tissue values at 1.5 T
| Tissue | T1 (ms) | T2 (ms) | Proton density | Source |
|---|---|---|---|---|
| White matter | 884 | 72 | 0.69 | Stanisz et al., 2005 |
| Grey matter | 1,124 | 95 | 0.80 | Stanisz et al., 2005 |
| Muscle | 1,008 | 44 | 0.72 | Stanisz et al., 2005 |
| Blood | 1,441 | 290 | 0.85 | Stanisz et al., 2005 |
| Subcutaneous fat | 343 | 58 | 0.90 | Gold et al., 2004 |
| Cerebrospinal fluid | 4,000 | 2,000 | 1.00 | usual values |
| Cortical bone | 250 | 0.5 | 0.05 | indicative |
| Oedema (recent stroke) | 1,300 | 130 | 0.84 | illustrative |
| Haematoma | 950 | 50 | 0.80 | illustrative (R2' + 60 s⁻¹) |

Proton densities are usual relative values.

## Files
| File | Role |
|---|---|
| `irm.js` | Engine: tissues, virtual patients, Bloch, isochromat ensemble, FFT, Bessel, ellipse transform, acquisition (exact engine and grid engine), reconstruction, measurements (testable with Node) |
| `index.html` | Interface, French / English; computations run in a Web Worker |
| `scanner.js` | Copy of the [CT simulator](https://github.com/Valentin-Auger-Laboratoire/scanner-tomographie) engine, for the "CT or MRI?" tab |
| `tests/test.js` | 422 tests |

## Running the tests
```bash
node tests/test.js
```
- **Bloch against analytical formulas**, within 10⁻⁹: spin echo, inversion recovery, gradient echo (180 random draws), echo train, Ernst angle.
- **Null TI**: formula = Bloch; STIR → T1·ln 2 when TR ≫ T1.
- **Isochromats**: sum in e^(−t/T2)·e^(−R2'·t); exact rephasing at the spin echo.
- **FFT** against the direct transform; **J1** against its integral representation and its zeros; **ellipse transform** against numerical integration.
- **Virtual patients**: properly nested ellipses, no overlap, sum of contributions = tissue.
- **Image**: mean values measured in the test phantom's tubes = Bloch within 2 % (T1, T1 inversion, gradient echo), 7 % in turbo.
- **Gibbs**: measured overshoot between 8.5 and 9.5 %; removed by Hamming.
- **Clinically known contrasts**: CSF dark in T1 and bright in T2, suppressed in FLAIR; fat suppressed in STIR; haematoma dark in T2*…
- **Noise**: measured = predicted within 3 %; laws in √averages, thickness, √bandwidth, matrix.
- **Chemical shift**: measured = 224 / bandwidth within 0.12 pixel, in both engines; none in phase.
- **Wrap-around** in phase at the predicted position, none in readout; **breathing ghosts** at N·TR/period pixels (±1).
- **Partial Fourier**, scan time, turbo line ordering.
- **Metal**: field in 1/r³; grid engine = exact engine without metal; bigger hole in gradient echo; steel > titanium; wider bandwidth = less distortion.

## Limitations
- **A single 2D slice**: no slice profile, no through-plane displacement near metal.
- Uniform coil, perfect pulses, no diffusion, no parallel imaging, no flow.
- Fat is a single peak at −3.5 ppm.
- In the grid engine (metal), T2* decay during readout is neglected.
- Oedema and haematoma values are illustrative: a real haematoma changes appearance with its age.

## References
- Bloch F. *Nuclear induction.* Phys Rev 70:460-474 (1946).
- Hahn EL. *Spin echoes.* Phys Rev 80:580-594 (1950).
- Stanisz GJ et al. *T1, T2 relaxation and magnetization transfer in tissue at 3T.* Magn Reson Med 54:507-512 (2005), values at 1.5 T.
- Gold GE et al. *Musculoskeletal MRI at 3.0 T: relaxation times and image contrast.* AJR 183:343-351 (2004), values at 1.5 T.
- Schenck JF. *The role of magnetic susceptibility in magnetic resonance imaging.* Med Phys 23:815-850 (1996).
- Haacke EM et al. *Magnetic Resonance Imaging: Physical Principles and Sequence Design.* Wiley, 1999.
- Press WH et al. *Numerical Recipes*, J1 approximation.

## Running locally
Open `index.html` in a browser (preferably through a small local server, for example `python3 -m http.server`, so that the Web Worker starts; otherwise the computations run on the page).

---

← [Portfolio](https://valentin-auger-laboratoire.github.io/portfolio/#projets)
