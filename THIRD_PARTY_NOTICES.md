# Third-party notices

Explodev Stage5 does not bundle these third-party libraries in this source package. They are optional build-time dependencies for the desktop software video backend.

## OpenH264

- Project: https://github.com/cisco/openh264
- License: BSD 2-Clause (the upstream source and binary redistribution notices must be retained when distributing the library).
- Used for H.264 Baseline software encoding.

## minimp4

- Project: https://github.com/lieff/minimp4
- License: CC0 1.0 public-domain dedication.
- Used for MP4 container muxing.

The Windows primary video backend is Media Foundation. Android continues to use Android MediaCodec and MediaMuxer. See `third_party/minimp4/README.md` for build configuration.

## MESA electron-conduction reference data

- The Full/Lite table generator can read `condtabl.data` from the user's installed MESA distribution and embeds its numeric table values into the generated `.s4` package.
- This update implements the documented spline and interpolation mathematics independently in C++; it does not copy the MESA Fortran implementation files into Explodev.
- The generated package contains data derived from the MESA distribution. Before redistributing generated `.s4` files or bundling the source data, review the applicable MESA Manifesto, license notices and data redistribution terms. This notice is not a legal determination.

## Thermal neutrino fits — Stage9FH

`src/neutrinos.cpp` is a standalone C++ translation of `sneut5_mod.py` from
pynucastro 3.2.0, Copyright (c) 2026, pynucastro developers, BSD-3-Clause.
The pinned reference and complete license are in `third_party/pynucastro/`.
Upstream: https://github.com/pynucastro/pynucastro
Reference: Itoh et al. 1996, ApJS 102, 411; inverse Fermi integral: Antia 1993.
The C++ simulator has no Python/pynucastro runtime dependency.
Keep the license with source and binary redistributions. This implementation
uses mean-ion fits (including the carbon liquid-metal approximation); it is
not a full multicomponent, crystalline, weak-rate or neutrino-transport model.

## Numerical-method references

The source contains numerical methods adapted from MESA, including solver, mesh, timestep and mixing implementations. Historical development records and the v1.0 technical reports identify the references. Removing implementation names from the user interface does not remove source attribution or applicable third-party terms. The original reference files are excluded from the public-core archive. The pynucastro BSD-3-Clause notice must accompany redistributions. No new license for the Explodev project itself has been selected in this preparation step; confirm project and third-party licensing before public distribution.

## RC1A internal naming and source attribution

Internal numerical implementation identifiers have been normalized. This does not change the origin or license of adapted methods. The original upstream copyright in `src/numerics/tdc.hpp` is retained. Legacy on-disk signatures `S4MESA03` through `S4MESA07`, `MESA25_VELOCITY_LAYOUT`, and `MESA25_TDC_FACE_HISTORY` retain their exact byte values for existing model and equation-pack compatibility. Diagnostic CSV names for the coupled MLT face are now `grad_coupled_face`, `D_coupled_face`, `grad_ad_coupled_face`, and `vc_coupled_face`.

Original implementation references (paths refer to the pre-rename tree):

- `src/conduction.cpp` (original line 19): // MESA's four-value bicubic representation: f, f_xx, f_yy, f_xxyy.
- `src/beta1f_mesh.hpp` (original line 98): // Centre-to-surface: MESA-inspired monitor budgets, composition-only floor,
- `src/mesh_plan.hpp` (original line 11): // the surface in xq, as in r12778 mesh_plan::pick_new_points and pick1_dq.
- `src/rc0_solver.hpp` (original line 71): // MESA-inspired staged mean/max residual limits with original non-energy safety gate.
- `src/rc0_solver.hpp` (original line 79): // r12778 uses selected mean/max; Gold2 uses the newer 5/10 iteration tiers.
- `src/conduction.hpp` (original line 16): // Native MESA condtabl.data data: z_log is log10(Zbar), values are log10(chi [erg cm^-1 s^-1 K^-1]).
- `src/star.cpp` (original line 508): // relativistic Fermi gas density at MESA's threshold to classify a zone
- `src/star.cpp` (original line 1863): // Native r25.12.1 check_lg_XNe_cntr and check_lg_XSi_cntr
- `src/star.cpp` (original line 2210): // r12778 mix_info: operate on diffusion conductance for
- `src/star.cpp` (original line 2214): // MESA mix_info::set_use_gradr clears both transport and
- `src/star.cpp` (original line 2297): // MESA r12778 add_overshooting stops its exponential tail
- `src/star.cpp` (original line 2810): // MESA mesh_adjust::do_lnR_and_lnd: interpolate enclosed volume
- `src/star.cpp` (original line 2930): // MESA mesh_adjust::do1_lnT uses the old zone at the
- `src/star.cpp` (original line 3768): // MESA line search owns damping; no old plateau fallback.
- `src/star.cpp` (original line 3985): // Predictive mixing-style boundary search, not an exact MESA PM port.
- `src/star.cpp` (original line 4367): // MESA-style outer coupling. Each iteration burns from the same
- `src/star.hpp` (original line 15): // MESA-style global resolution transition at high central temperature.
- `src/star.hpp` (original line 20): // MESA-style mesh functions: weighted log P, log T, and log10(X(He4)+param).
- `src/star.hpp` (original line 29): // MESA-style dominant nuclear-category sensitivity control.
- `src/mesh_functions.hpp` (original line 10): // MESA-compatible mesh monitor functions and local delta_gval_max factors.
- `src/interp1d.hpp` (original line 92): // solution for specified endpoint first derivatives; MESA condint uses flag 3,
- `src/timestep.hpp` (original line 13): // MESA-style most restrictive normalized soft limit. Hard gates stay separate.
- `src/rotation_mixing.hpp` (original line 21): // Approximate diffusive closure, not a literal MESA/Heger port.
- `src/mesa_recovery.hpp` (original line 4): // r12778 prepare_to_retry / do1_backup, with one reversible generation.
- `src/mesh_functions.cpp` (original line 83): // outer neighbour, as in the MESA support routine.
- `src/mesh_functions.cpp` (original line 118): // MESA-style three-point smoothing, bounded to at most three passes.
- `src/mesa25/mass_adjust.hpp` (original line 8): // MESA r25.12.1 adjust_mass.f90::revise_q_and_dq (merged 608–833).
- `src/mesa25/bcyclic.hpp` (original line 2): // Source: MESA r25.12.1 star_bcyclic.f90, bcyclic_factor/cycle_onestep,
- `src/mesa25/solver_metrics.hpp` (original line 7): // r25.12.1 solver_support.f90: set_xscale_info, sizequ, sizeB.
- `src/mesa25/line_search.hpp` (original line 7): // Reconstructed from r25.12.1 solver_support/adjust_correction, merged 119437--119651.
- `src/mesa25/tdc.hpp` (original line 2): // Port of r25.12.1 turb/private/{tdc,tdc_support}.f90 and turb/public/turb.f90::set_TDC.
- `src/mesa25/solver_controls.hpp` (original line 12): int mlt_implementation=1; // 0=Beta2C mixing family, 1=ported MESA mixing family

The upstream GPL and LGPL license texts from the retained reference tree are included in `third_party/numerics_licenses/`. License applicability and compliance for the complete distribution still require review.
