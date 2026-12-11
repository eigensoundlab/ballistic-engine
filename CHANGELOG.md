# Changelog

## Unreleased

- DOI for all versions, 10.5281/zenodo.25107033, in `CITATION.cff` and the README; Ballistic Foley Lab is referred to
  by its DOI, 10.5281/zenodo.25106204, in `CITATION.cff` and `.zenodo.json`.
- Release workflow: a release made on GitHub's page (which makes the tag and starts the workflow) gets the files added
  to it, keeping its notes, instead of the run failing with "a release with the same tag name already exists". Run by
  hand with a tag (v0.5.1), it builds that tag and adds the files to its release.

## 0.5.1 - 2026-12-11

A maintenance release: the sound does not change. Every preset renders as in 0.5.0, sample for sample, still
following Ballistic 3603078 (73 of its 173 presets; the others answer `BE_ERR_KIND`).

- Citation and archiving: `CITATION.cff` (GitHub's "Cite this repository") and `.zenodo.json` name the author with
  ORCID 0000-0002-1041-814X, the licence and keywords, and record that the engine is derived from Ballistic Foley Lab.
  This is the first release archived on Zenodo, which gives it a DOI. `tests/test_metadata.py`, run in CI, keeps the
  version in `CMakeLists.txt` and `CITATION.cff` in step.
- CI and the release builds use current versions of GitHub's actions (checkout, setup-node, setup-python and
  upload-artifact 7, setup-dotnet 6, download-artifact 8) in place of version 4, which ran on Node 20.
- Downloads as before: the library, CLI, header and Python binding for Linux (x64, arm64), macOS (universal),
  Windows (x64, arm64) and Android (arm64-v8a, armeabi-v7a, x86_64), and a Unity package with the C# binding.

## 0.5.0 - 2026-11-19

- Follows Ballistic 3603078, which adds a family of game sounds (liquids, mechanisms, heat, fire, footsteps, voices,
  handling). Those kinds are not ported yet: they answer `BE_ERR_KIND`, and `be_preset_supported()` says no for
  their 98 presets, so a host can render them with the JavaScript engine meanwhile.
- New rooms from Ballistic: small room and cave.
- Finishing a loop: the sub drops of the Weight filter now come from the kept period, found after one period of
  warm-up, and repeat in every period, so a loop with sharp onsets closes cleanly through the action filters. Loops
  without onsets in the kept period are unchanged.
- 73 of Ballistic's 173 presets render. Conformance: 376 sounds on two seeds, largest difference 3e-5.

## 0.4.0 - 2026-11-19

- **Jet and rocket**: thrust, mass and drag along the path; jet mixing noise with its Strouhal peak, supersonic
  crackle, chug, turbine whine, ground effect; ignition and cut-off; launch, fly-by, landing with a braking burn
  that reaches touchdown speed at the pad, and a static burn as a seamless loop. Payloads and impacts. Presets
  launcher, incoming, salvo, booster, rlanding, jet, thruster.
- **Rotor**: rotor speed from weight, size and blade count; blade-pass tones, vortex noise, rotors beating against
  each other, blade slap, motor whine; hover as a seamless loop, fly-by, take-off, landing. Presets quad, quadpass,
  swarm, heavylift, quadland, heli, helihover.
- Every kind Ballistic models is ported: 73 of its 83 presets render; the other 10 need a recording.

## 0.3.0 - 2026-11-19

- **Discharge**: thunder from a crooked channel split into stretches (Few), branches, return strokes, sustained arcs
  with plasma hiss, charger whine, coil kick and LC ring. Presets arcgun, coilgun, tesla, stun, spark, lightning,
  closestrike.
- **Implosion**: Rayleigh-Plesset collapse of a cavity in air or water, the shell's groan before it fails, its
  fracture and the pieces falling. Presets tube, vactank, bubble, hull.
- **Destruction**: pieces by a power law, free fall and bounces by restitution, cracks, stick-slip creaks and groans
  before the break, fine debris, concrete rubble, gravel grains. Presets window, crate, wall, wallgravel, gantry
  (potshatter, potdrop and knockglass need a recording).
- **Forcefield**: a driven sheet of modes, or a reduced plasma model - shear, fast and slow waves, reconnection
  crashes, chorus, solitons, kink disruption - with impact, power-up and collapse. Hums render as seamless 4 s loops,
  their filters and room wrapped round the seam: `be_is_loop()`, and `be_finish_loop()` finishes a loop as a loop.
  Presets shield, shieldhit, shieldup, shielddown, reactor, barrier, plasma, plasmahit, kink, tokamak, chorus.
- 59 of Ballistic's 83 presets render; rockets and rotors are next. Conformance: 608 sounds, largest difference 4e-5.
- Releases: GitHub Actions builds the library for Linux (x64, arm64), macOS (universal), Windows (x64, arm64) and
  Android (three ABIs) on every version tag, with a Unity package.
- Python binding: `Sound.loop`; C#: `BallisticSound.Loop`.

## 0.2.0 - 2026-11-19

- **Blaster**: the weapon chain. Launchers: a struck dispersive line with echoes, thump and body (can, tube, plate),
  a rail gun (charge whine, capacitor dump, plasma flash, both rails ringing with bending waves), a coil gun (stages
  firing closer together), a gas nail gun (valve, Helmholtz chamber, quarter-wave barrel, dispersive return spring).
  Bolts: plasma bolts and beams heating a channel of air (N-waves per stretch, the whump of the core), pulsed beams,
  the bolt's own voice with Doppler, slugs with crack, wake and plasma sheath. Targets: ablation, plates of steel,
  aluminium, glass, ice and wood ringing with bending waves, concrete, water with splash and collapsing steam
  bubbles, spatter, and the hot spot sizzling and ticking as it cools. Presets pew, pewecho, pulse, cannon, wire,
  plasmabolt, plasmarifle, laser, pulselaser, railgun, raildown, coilslug, nailgun, thundersheet, icesheet,
  boltwater (knockfire needs a recording).
- `be_check()` and `be_preset_supported()`: what a render would answer, without rendering. `--list` marks presets
  that need a recording; the bindings use it.
- The blaster's tables (bodies, plates, ablation) and Ballistic's 8192-point sine table are generated from the
  reference too.
- Conformance: 344 sounds, largest difference 2e-5. Blasters render 5 to 8 times faster than on V8.

## 0.1.0 - 2026-11-19

The first release: Ballistic Foley Lab's engine (0.1.0, 45a3f91) in C, for the sounds games fire most.

- **Projectile**: drag-based flight, Mach cone timing, N-wave crack (Whitham), muzzle blast (Friedlander) with
  propellant jet, wake with Doppler and tumble, ricochet and bowstring launches, impacts on Ballistic's six
  materials, explosive payloads, bursts. Presets rifle, ear, burst, pistol, sniper, tank, mortar, arrow, ricochet,
  swing, flyover.
- **Explosion**: cube-root blast scaling, re-collapse shock, rumble, ground shock ahead of the air blast, fragments
  flying past, debris landing as modal hits or as grains of Ballistic's synthetic gravel. Presets charge, fragstorm,
  bigblast, gravelblast, barrage.
- Rooms: Ballistic's eight-line delay network with its seven environments.
- Ballistic's finishing for action, its four presets and nine parameters.
- Every parameter and preset of Ballistic by name, generated from its engine (`tools/gen_tables.mjs`); kinds not
  ported yet answer `BE_ERR_KIND`.
- `ballistic-render`, a Python binding (ctypes) and a C# binding for Unity and .NET.
- Conformance with the JavaScript engine, sample for sample, on every supported preset: 176 sounds, largest
  difference 2e-5. 5 to 14 times faster than the JavaScript on V8.
