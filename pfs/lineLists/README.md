# Line lists

Reference lines for the PFS calibration lamps and the night sky, read by
`pfs.drp.stella.ReadLineListTask`. The column layout and the meaning of the
status and source bits are given in each file's header (written by
`ReferenceLineSet.writeLineList`).

## Tools

The lists are built and updated with `pfs.drp.stella.lineLists` in drp_stella
(PIPE2D-1982). Every step that writes or changes a list has a script in
drp_stella's `bin.src`; run a script with `--help` for its options.

| step | script | module |
|---|---|---|
| download NIST lines (and levels) | `fetchNistLines.py` | `nist` |
| build a list for one species from NIST | `buildNistLineList.py` | `nist` |
| add NIST transitions to a list | `addNistTransitions.py` | `nist` |
| identify lines missing from NIST's line list | `findNistTransitions.py` | `nist` |
| measure a lamp's intensities from a visit | `measureLineIntensities.py` | `intensities` |
| flag resonance families BROAD | `flagBroadFamilies.py` | `broad` |
| list the lamps lit in each visit | `scanLampHeaders.py` | `lamps` |

For example, the intensities of `HgCd.txt` and `Ar_IIS.txt` are measured with

    measureLineIntensities.py HgCd.txt HgCd.txt --collection u/rhl/pfi-arcs-master2 --visit 148323 \
        --previous Ar.txt --minPreviousFrac 0.01
    measureLineIntensities.py Ar_IIS.txt Ar_IIS.txt --collection u/rhl/iis-arcs --visit 148141 \
        --engineering --integratedSN 30 --previous Ar.txt

and `Kr.txt`'s BROAD flags are set with `flagBroadFamilies.py Kr.txt 1s2 1s4`.
The analyses whose result is a judgement rather than a file (the BROAD widths
and shifts, the HgCd warm-up, the He lamp's behaviour) are library functions:
`broad.familyWidthExcess`, `broad.familyShifts`, `lamps.warmupGrowth` and
`lamps.heLampLevels`.

## One file per lamp

A line's intensity, its flags and even which lines appear depend on the lamp:
its fill gas and pressure, its impurities, and how warm it is. So the lists
are per **lamp**, not per element. `ReadLineListConfig.lightSourceMap` maps
each lamp to its file. The lines are then filtered to the elements that the
lamp contains (`lsst.obs.pfs.utils.getLampElements`).

| lamp (header) | fibres | file | elements kept |
|---|---|---|---|
| `Ar`, `Kr`, `Ne`, `Xe` | PFI (science) | `Ar.txt`, `Kr.txt`, `Ne.txt`, `Xe.txt` | the element |
| `HgCd` | PFI | `HgCd.txt` | Hg, Cd, Ar (the Ar buffer gas) |
| `HgAr` | PFI (used 2020–2024) | `HgAr.txt` | Hg, Ar |
| `<lamp>_eng` | engineering (IIS) | `<lamp>_IIS.txt` | the element(s); `He_eng` also O |

An IIS lamp (`<lamp>_eng`) uses its own `<lamp>_IIS.txt` if the map has an
entry for it. Otherwise it falls back to the PFI lamp's file. When a PFI lamp
and an IIS lamp of the same element are both lit, the PFI copy of each
shared line is kept.

`contamination.txt` (O I, via the `OI` light source), `skyLines*.txt` and
`galaxy.txt` aren't lamps.

## Intensities

Intensities flagged `EMPIRICAL_INTENSITY` (source bit 64) were measured from
PFS arc spectra. They are in counts per second, per pfsArm exposure time, and
quartz-normalised. Unflagged intensities are catalogue values, in arbitrary
units.

| file | visit | reduced in | notes |
|---|---|---|---|
| `Ar.txt` | 148314 | `u/rhl/pfi-arcs-master2` | PIPE2D-1890, PIPE2D-2004 |
| `Kr.txt` | 148320 | `u/rhl/pfi-arcs-master2` | PIPE2D-1890, PIPE2D-2004 |
| `Ne.txt` | 148326 | `u/rhl/pfi-arcs-master2` | PIPE2D-1890, PIPE2D-2004 |
| `Xe.txt` | 148317 | `u/rhl/pfi-arcs-master2` | PIPE2D-1890, PIPE2D-2004 |
| `HgCd.txt` | 148323 | `u/rhl/pfi-arcs-master2` | PIPE2D-1958, PIPE2D-2004; last exposure of a 3-exposure sequence |
| `He_IIS.txt` | 148332 | `u/rhl/PIPE2D-1958-He` | PIPE2D-1958; engineering fibres |
| `HgAr_IIS.txt` | 148142 | `u/rhl/iis-arcs` | PIPE2D-1958/1959; engineering fibres |
| `Ar_IIS.txt`, `Kr_IIS.txt`, `Ne_IIS.txt` | 148141, 149798, 149797 | `u/rhl/iis-arcs` | PIPE2D-1959; engineering fibres |
| `HgAr.txt`, `H_IIS.txt` | — | — | catalogue values |

How the intensities were measured:

- **Method.** All a lamp's lines are fitted at once, with known wavelengths,
  the pipeline LSF and a spline continuum, on the clipped mean of the
  quartz-normalised spectra. Faint and undetected lines are kept, with their
  errors, so they can be cut on S/N downstream.
- **LSF.** The PFI lists use the reduction's default LSF (`reduceExposure`
  with `doArmLsf=False`, a Gaussian per arm), not the measured `armLsf`
  calibration. With the measured LSF, faint lines next to bright ones (which
  the measured LSF's wings partly absorb) change by large factors, and a few
  unresolved companions rise above the LSF fit's 2% neighbour threshold (e.g.
  Ne 640.2845, which would cause 640.402 to be rejected). The pipeline uses
  the intensities only to rank lines and to set thresholds, so the default
  LSF is adequate; the median line differs between the two by 0.4-2%.
  Since PIPE2D-1940 the merged spectra's LSF (`CombinedLsf`) includes the
  broadening by resampling onto the merged wavelength grid (0.08 nm pixels).
  At fibre 1000 its rms is 1.05–1.08 pixels in b, 1.42–1.45 in r and
  1.35–1.47 in n, against 1.01 (b) and 1.36 (r, n) in `u/rhl/shaka-arc`,
  which the lists were first measured from. Most of PIPE2D-2004's change to
  the bright lines comes from this wider LSF, not from the cosmic-ray and
  saturation fixes: a profile 5% too narrow underestimates a line's flux by
  about 2.5%, and the bright (S/N > 30) lines rose by a median of 2–3% (Kr
  1.8%), whereas the new tool changes them by 0.2–0.8% from the same
  reduction. The fit uses one fibre's LSF (fibre 1000) for the mean of all
  fibres.
- **Lines beside brighter ones.** A line within about 1 nm of a line several
  times brighter isn't determined by the fit: its residuals around bright
  lines are 2–7% of their peaks, more than many such companions' fluxes
  (0.2–4%). The intensity of such a line depends on the LSF model, whichever
  is used, and can change by large factors between measurements or be zero:
  Ar 707.0685, Ne 614.421, 635.361, 794.633 and 863.769 and Hg 820.29 were
  bright (S/N > 30) and are now zero. `intensityErr` is the statistical error
  of the fit only, and doesn't include this.
- **Exposure time.** The fluxes are divided by the mean of the pfsArms'
  exposure times. `pfsMerged.identity.expTime` is their sum (PIPE2D-1957).
- **PFI and IIS scales differ.** The IIS (engineering-fibre) intensities are on
  their own scale and are not comparable with the PFI lamps'.
- **Bright IIS lines use integrated fluxes.** The PFI-calibrated LSF doesn't
  describe the 60 µm IIS fibres (the PFI fibres are about 120 µm), so IIS line
  groups with S/N > 30 use the flux integrated over ±0.6 nm. Blended lines are
  split by their fitted ratios.
- **Unmeasured lines.** In `HgCd.txt` and the IIS lists, lines outside the PFS
  range or otherwise unmeasured get their previous intensity, scaled by the
  median measured/previous ratio, and have no error. In Ar, Kr, Ne and Xe.txt
  they keep the intensities they had: catalogue values, except for the lines
  under "Lines that couldn't be measured". A previous intensity that is itself a
  catalogue value gives a scaled intensity that is uncertain by a factor of a
  few (catalogue/measured ratios scatter by about 0.5 dex). The IIS lists'
  measured/previous ratios also depend on the arm (b is 2–4× lower than r:
  Kr_IIS/Kr 0.53 against 1.02, Ne_IIS/Ne 0.006 against 0.023), so a scaled
  line in b can be that much too bright. `HgCd.txt`'s Ar scale uses only the
  Ar lines at least 1% of `Ar.txt`'s brightest (`--minPreviousFrac 0.01`):
  the fainter ones are mostly Hg or Cd flux, with measured/previous ratios
  10–10^5 times those of the brighter ones.
- **Lines that couldn't be measured.** A line that was measured before but
  can't be fitted now keeps its previous intensity, without an error or
  `EMPIRICAL_INTENSITY`. There are 18: Kr 810.625 and 810.659 (inside the
  saturation mask of 811.513), twelve Ne lines at 401–487 nm, Xe 616.564,
  620.801 and 684.673, and Hg 1033.51.
- **The ×12 correction (PIPE2D-1957) was once over-applied** to scaled lines
  whose previous intensity was a catalogue value: 25 lines in `Ar_IIS.txt`,
  65 in `Kr_IIS.txt`, 147 in `Ne_IIS.txt` and `HgCd.txt`'s 25 Ar lines
  outside the PFS range were 12× too bright. `Ar_IIS.txt`, `Kr_IIS.txt`,
  `Ne_IIS.txt` and `HgCd.txt` were regenerated with
  `measureLineIntensities.py` (PIPE2D-1982), using the PFI lamp's list
  (`Ar.txt` for HgCd's Ar lines) as `--previous`. The measured lines are
  unchanged. HgCd's Ar scale became the median ratio of its S/N > 30 Ar lines
  (×10^-3.55, previously 10^-3.52); PIPE2D-2004 changed it to 2.2×10^-4
  (10^-3.65; see below).
  `HgAr_IIS.txt` and `He_IIS.txt` were left as they were. Regenerating
  `HgAr_IIS.txt` with `measureLineIntensities.py` would change it: its
  unmeasured Ar lines would fall by ×0.60 (the median measured/previous Ar
  ratio is now 0.125, against 0.208), and the 763.721 Ar I / 763.730 Hg I
  blend would be split 50:50 instead of being given entirely to Ar.
- **Cosmic-ray damage in the PFI lists (fixed in PIPE2D-2004).** The PFI
  exposures are the third of same-lamp triplets. The lists were first
  measured from a reduction with the default cosmic-ray grouping, which masked
  the cores of bright lines as cosmic rays where the lamp was brighter than in
  the other two exposures (PIPE2D-2003); about 20 bright (S/N > 30) lines in
  each of `Kr.txt`, `Xe.txt` and `HgCd.txt` were wrong by more than 2%, a few
  by ×2–3. They are now measured from `u/rhl/pfi-arcs-master2`, reduced with
  drp_stella master and `-c cosmicray:grouping=separate`. The IIS lists'
  exposures were each reduced on their own, so they are unaffected.
- **Saturation in the PFI lists (fixed in PIPE2D-2004).** The PFI arcs are
  saturated in many fibres (Kr 148320 in all but 5 of 2394). Fibres with a
  saturated pixel used to be dropped entirely, so `Kr.txt` was measured from 5
  fibres (one HOME and four broken). Its unsaturated bright lines were 1.8%
  low, like the other lamps' (see "LSF"), and its 263 lines below S/N 30 were
  too bright (they are now a median 25% lower). Now only the pixels within 10
  pixels of a saturated pixel are ignored, and fibres whose status says to
  ignore their flux (or BAD_PSF) are excluded. Lines within the mask in more
  than 5% of fibres (the threshold at which the LSF fit drops a line) are
  measured from the remaining fibres and their wings, and are less reliable:
  Kr 760.364 (99%), 811.513 (100%, and now the brightest line in `Kr.txt`),
  810.625 and 810.659 (100%; not fitted, see "Lines that couldn't be
  measured"), 830.039, 830.367 and 830.548 (82%),
  877.541, 877.646, 877.916 and 878.266 (88%), 893.114 (65%) and 828.984 (5%);
  Xe 882.183 (78%); Ar 912.547 (18%); in `HgCd.txt`, Hg 546.227 (46%) and
  Ar 545.317 (22%, inside 546.227's mask).
  New exposures short enough not to saturate are needed (PIPE2D-2054).
- **Lists rescaled from the regenerated PFI lists (PIPE2D-2004).** The
  unmeasured lines of `Ar_IIS.txt`, `Kr_IIS.txt`, `Ne_IIS.txt` and
  `HgCd.txt`'s Ar lines are scaled from the PFI lists (`--previous`), so they
  were regenerated too. Compared with master, the scaled lines change by
  ×1.067 (Kr_IIS), ×0.94–1.00 (Ne_IIS), ×0.989 (Ar_IIS) and ×0.78–0.82
  (HgCd, whose Ar scale is now 2.2×10^-4; see "Unmeasured lines"). The
  bright measured lines of the IIS lists change by up to 0.6%, and in
  `Kr_IIS.txt` by up to 5.6%: pixels where only one fibre is unmasked are now
  used, not dropped.
- **Lamp behaviour.** See "HgCd lamp warm-up" and "IIS He lamp" below.
- **Future refit.** The intensities will be refit with the PFS LSF model once
  it includes the IIS/PFI fibre sizes and the halo around each line image.

## HgCd lamp warm-up

The HgCd lamp is turned on and left until a photodiode detects the Cd (about
200–300 s), then its voltage is lowered and a series of exposures is taken.
The shutter sets the exposure time (`W_CLHGCT`), not very accurately. The Cd
(and Hg) is still vaporising during the series, so **the Cd lines brighten
relative to Hg through it**.

It was measured on the b arm with Cd 508.7 / Hg 436.0, which doesn't depend
on the exposure time, relative to each series' first exposure. Errors come
from the scatter between spectrographs. The sample is all 41 multi-exposure
series from 2024–2026.

| time since first exposure | before 2026-07 | since 2026-07 |
|---|---|---|
| 2 min | ×1.119 ± 0.002 (scatter 0.012, 33 series) | ×1.225 ± 0.003 (3 series) |
| 4 min | ×1.194 ± 0.004 (scatter 0.018, 20 series) | ×1.371 ± 0.002 (3 series) |
| about 7 min | ×1.7 (1 series) | — |

- **No plateau yet:** the growth doesn't level off within a normal 3-exposure
  series.
- **A step between 2026-05-05 and 2026-07-08:** there are no HgCd series in
  between. The growth at 4 min averaged 1.19 (scatter 0.02) from 2024 to 2026-05 (1.238 in
  2026-03), then 1.37 on 2026-07-08, 07-24 and 09-01. The first-exposure Cd/Hg
  also rose, from about 0.89 to 0.96. Each series is measured to about ±0.001,
  so the step is unambiguous. Its cause is unknown: nothing is known to have
  changed.
- **Hg itself is stable:** Hg 404.8 / 436.0 changes by at most 2% within a series.

**`HgCd.txt` represents the third exposure (148323, about 4 min) of a
post-step series.** So its Cd intensities relative to Hg are about 1.37× those
of a first exposure, and about 1.15× those of a pre-step third exposure. Treat
HgCd's Cd/Hg intensity ratios as uncertain at the ~15–40% level, depending on
when in a series, and in which period, an exposure was taken (PIPE2D-1969).

## IIS He lamp

The He lamp is a different design from the other IIS lamps. It was measured
on 30 He_eng exposures in 20 series (2026-04-30 to 11-01, engineering fibres;
errors from the scatter between spectrographs). Each exposure's He I rate is
compared with the lamp's *settled level*: the median of the exposures that
aren't the first of their series.

- **After the first exposure it is stable.** Later exposures in a series agree
  to < 1%, and from night to night they're within ±5% of the settled level
  (He I 706.72 at about 720–800 counts/s), independent of exposure time
  (37–157 s).
- **The first exposure is unreliable.** In the six multi-exposure series it
  is low in four, by 5%, 8%, 14% and 60% (142263), and 2% high in two. The
  first exposures of all 20 series span 0.40–1.07 of the settled level.
- **He I line ratios hardly change.** Within a series 728.34/706.72 rises by
  0.5–1.8% and 667.99/587.73 by 2–3%. There's no HgCd-like growth.
- **The O I impurity burns off.** O I 777.4 / He I 706.7 falls to 0.58–0.68
  of its first-exposure value within 2–11 min. Settled exposures have
  0.007–0.009; first exposures 0.007–0.030, highest at first use and after
  long gaps. `He_IIS.txt` (from 148332, the third exposure of 2026-09-01, at
  0.008) represents a settled exposure; a first exposure can have up to 4×
  more O I.

Don't use the first exposure of a He_eng series for intensities. An
experiment to characterise the first-exposure behaviour is proposed on
PIPE2D-1969.

## Wavelengths and transitions

Wavelengths are in vacuum. Transitions are from NIST ASD (source bit `NIST`),
written as `lower->upper` levels in the form `<valence>_<term>_<J>`. Lines that
NIST lists as unresolved blends of several components join the tokens with
`;`. Components closer than 0.06 nm are merged into one line, at the
g·A-weighted mean Ritz wavelength, with the J values joined by `/` (e.g.
`2p_3P*_0/1/2->3d_3D_1/2/3`). `UNKNOWN` means NIST doesn't classify the line.

Some lines aren't in NIST's line list. **Cd I 1039.748** (5s5p ¹P₁ – 5s6s ¹S₀)
uses its Ritz wavelength from NIST's energy levels. Three Cd I lines ending on
5f ³F (1126.933, 1163.489, 1165.900) use PFS-measured wavelengths (±0.03 nm;
source `MANUAL|NIST`).

## BROAD

`BROAD` (status bit 16) marks lines that are pressure-broadened in **these**
lamps. A line is broadened in this way if its lower level is a J = 1
resonance level, i.e. one that decays directly to the ground state. Collisions
with the lamp's ground-state atoms broaden that level (resonance broadening),
by an amount proportional to the density times the resonance line's f·λ. So
**BROAD depends on the lamp's fill pressure as well as on the line**, and the
flags apply to the lamps that were measured. The PFI lamps' fill pressures are
Ne 3, Ar 45, Kr 60 and Xe 20 Torr.

Flags are set by family: every line ending on a broadened level is flagged,
in every arm. The excess Lorentzian width (FWHM) was measured in the r arm,
relative to the same lamp's other lines of similar brightness:

| lamp | 1s₂ (`ns_2[1/2]*_1`) | 1s₄ (`ns_2[3/2]*_1`) | flagged |
|---|---|---|---|
| Ar | +5.1 GHz (+4.2 in n) | +0.1 GHz | 1s₂ |
| Kr | +6.2 GHz | +8.1 GHz | 1s₂, 1s₄ |
| Xe | +2.9 ± 2.4 GHz | +3.3 GHz | 1s₂, 1s₄ |
| Ne | +1.4 GHz (2σ) | −0.6 GHz | none |

- **Thresholds.** A family is flagged if its excess is ≥ 3σ and ≥ 2 GHz.
- **Xe 1s₂** is flagged because its resonance line's f·λ predicts about 0.65×
  the 1s₄ width, consistent with the measurement.
- **Ne** isn't broadened at 3 Torr (about 0.1 GHz predicted). **Ar 1s₄**'s
  resonance line has about 4× less oscillator strength than 1s₂'s.
- **The b arm can't measure these widths** (about 100 GHz per pixel), so its
  flags follow from the family (PIPE2D-1945).

**The broadened families are also shifted to the blue.** In the r arm (all
four spectrographs) their centroids are offset from the same lamp's other
lines by:

| family | shift |
|---|---|
| Ar 1s₂ | −0.017 ± 0.004 px (−1.4 pm) |
| Kr 1s₂ | −0.015 ± 0.003 px |
| Kr 1s₄ | −0.018 ± 0.002 px (−1.6 pm) |
| Xe 1s₄ | −0.012 ± 0.006 px |

The unbroadened families (Ar 1s₄, Ne) show ≤ 0.004 px. The shift is about
−0.1 times the broadening, and is not in NIST's low-pressure wavelengths. The
lamps' overall offsets are small: relative to Ne, Ar is +0.008 ± 0.003 px and
Xe is 0.000 ± 0.003 px. Lines flagged BROAD should therefore not be used for
wavelength calibration at the 0.01 px level.

The IIS lamps were measured the same way, using all 64 engineering fibres
(arcs 149797, 149798 and 148141), r arm:

| lamp | 1s₂ | 1s₄ | flagged |
|---|---|---|---|
| Ar_IIS | +6.0 GHz (5σ) | −0.1 GHz | 1s₂ |
| Kr_IIS | +1.3 ± 1.7 GHz | +2.9 ± 5 GHz | none |
| Ne_IIS | +1.3 GHz (1σ) | −0.2 GHz | none |

The IIS Kr lamp's 1s₂ width is ~3σ below the PFI Kr lamp's, suggesting a
lower fill pressure. HgAr_IIS (a new lamp) and HgCd's Ar buffer-gas lines are
not flagged. `ReadLineListTask` keeps BROAD lines. They are left out of the detectorMap
fits (`FitDetectorMapTask` and `AdjustDetectorMapTask` ignore `lineFlags =
["BAD"]`, and BAD includes BROAD), the LSF fit (`FitLsfTask`,
`excludeCatalogueBroad`) and the aperture-correction fit.
