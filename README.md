<div align="center">

# Moskvich 408

**A 1964–66 Soviet sedan, rebuilt in code from drawings and photographs,<br>with a 1:24 multicolour kit for the Bambu Lab P2S.**

![Moskvich 408, front three-quarter view](renders/front34.jpg)

[3D model](out/moskvich408.glb) · [Blender file](out/moskvich408.blend) · [Print project, 0.4 mm](out/print/moskvich408_1-24_P2S_0.4mm.3mf) · [STL parts](out/print/stl)

</div>

The car is an early home-market 408: two round headlamps, the slotted grille with its enamel shield badge, and tall red tail lamps set in the fins. No existing 3D model was used. Python code turns outlines measured from drawings into smooth body surfaces, cuts them into panels, and builds every other part around them.

> [!NOTE]
> **The kit has not been printed yet.** It slices without errors and fits together in simulation, but the clearances are untested in plastic. If you print one, please open an issue with photos.

## Gallery

| | |
|:---:|:---:|
| ![Rear three-quarter](renders/rear34.jpg) | ![Front three-quarter, right side](renders/front34r.jpg) |
| ![Low front view](renders/low.jpg) | ![Side](renders/side.jpg) |
| ![Front](renders/front.jpg) | ![Rear](renders/rear.jpg) |
| ![Grille, headlamp and bumper](renders/detail_front.jpg) | ![Fin, tail lamp and boot](renders/detail_rear.jpg) |
| ![Interior](renders/interior.jpg) | ![Wheel and hubcap](renders/wheel.jpg) |

<div align="center"><img src="renders/top.jpg" alt="Top view" width="70%"></div>

## Files

| File | What it is |
|---|---|
| [`out/moskvich408.glb`](out/moskvich408.glb) | Full-size textured model. Drop it into [this viewer](https://gltf-viewer.donmccurdy.com/) to spin it in a browser. 4.7 MB, 1.56 million triangles. |
| [`out/moskvich408.blend`](out/moskvich408.blend) | The same car as 236 named parts, with studio lighting and cameras. Made with Blender 4.4. |
| [`…P2S_0.4mm.3mf`](out/print/moskvich408_1-24_P2S_0.4mm.3mf), [`…P2S_0.2mm.3mf`](out/print/moskvich408_1-24_P2S_0.2mm.3mf) | Bambu Studio projects with colours, supports and plates set up |
| [`out/print/stl/`](out/print/stl) | 29 separate parts at 1:24. GitHub shows these in 3D. |
| [`renders/`](renders) | All pictures, cars in 4K |
| [`src/`](src) | The code that generates everything |

## The 1:24 kit

![Exploded view of the print kit](renders/kit_exploded.jpg)

The kit is not a shrunken copy of the display model. Its parts are rebuilt as solids with printable walls, engraved panel lines and fit clearances. Assembled, the body is about 168 mm long.

| Kit assembled | Parts as printed |
|:---:|:---:|
| ![Assembled kit](renders/kit_front34.jpg) | ![Kit parts laid out](renders/kit_plates.jpg) |

| Plate | Colours | 0.4 mm nozzle | 0.2 mm nozzle |
|---|---|---|---|
| 1. Body with bright trim | paint, silver | 16 h 24 min, 148 g | 41 h 12 min, 170 g |
| 2. Chassis, dashboard, tyres | black | 1 h 54 min, 31 g | 5 h 18 min, 26 g |
| 3. Grille, bumpers, wheels, plates | silver, black, red, cream | 2 h 6 min, 25 g | 6 h 48 min, 34 g |
| 4. Seats, tail lamps | red | 1 h 30 min, 17 g | 3 h 35 min, 13 g |
| 5. Windows, lenses | clear | 2 h 33 min, 17 g | 5 h 27 min, 14 g |

These are Bambu Studio estimates, including supports and purge.

- **One AMS is enough.** The kit uses six filaments, but never more than four on a plate. Swap spools between plates.
- **Start with plate 3.** With the headlamp lenses from plate 5, it is a quick test of the 0.15 mm fit clearance.
- **To save time,** print the body in one colour and paint the trim. Most of plate 1 is spent changing filament.

<details>
<summary><b>Assembly order</b></summary>

1. Remove the supports, including those inside the cabin.
2. Glue in the windows from inside: windscreen, rear screen, then the sides.
3. Fit the lenses to the grille, then the grille and the other lamps to the body.
4. Fit the steering wheel to the dashboard. Slide the dashboard and seats in from below.
5. Press the chassis up against the four ledges inside the sills.
6. Press the tyres onto the rims. Thread the axles through the chassis and glue only the rims to them, so the wheels turn.
7. Glue on the bumpers and number plates.

</details>

## How accurate is it?

| | Published | Model |
|---|---|---|
| Length | 4090 mm | 4095 mm |
| Width | 1550 mm | 1548.5 mm |
| Height | 1480 or 1440 mm, sources disagree | 1480 mm |
| Wheelbase | 2400 mm | 2400 mm |
| Track, front / rear | 1237 / 1227 mm | 1237 / 1227 mm |

The model was also compared with photographs of real cars by solving for the camera position. Body points typically land 11 mm off in the rear view and 27 mm off in the front view (worst cases 31 and 62 mm).

**Estimated, not verified:** body curvature between the drawn outlines, interior dimensions, and all colours. The boot script is a similar typeface, not a trace of the badge. The number plate is fictional.

**Simplified:** the engine and underbody. The doors and bonnet do not open.

Factory drawings would settle the height and the body curves. If you have any, please open an issue.

## Build it yourself

You need Python 3.11. The scripts use macOS system fonts, and the print export also needs Bambu Studio installed in `/Applications`.

```bash
python3.11 -m venv .venv
.venv/bin/pip install -r requirements.txt
cd src
../.venv/bin/python build.py            # out/moskvich408.blend
../.venv/bin/python export_glb.py       # out/moskvich408.glb
../.venv/bin/python export_kit.py /tmp  # STL parts and both 3MF projects
../.venv/bin/python fitcheck.py         # can every part be fitted?
../.venv/bin/python kitcheck.py         # voids, collisions, wall thickness
./slice_test.sh /tmp                    # slice all plates in Bambu Studio
```

Body shape lives in [`src/body.py`](src/body.py), panel cuts in [`src/panels.py`](src/panels.py), and the print kit in [`src/printkit.py`](src/printkit.py).

## Method

Outlines, panel lines and overall dimensions come from published drawings, specifications and photographs of surviving cars. None of that reference material is included here. Everything in this repository was generated by the code in [`src/`](src).

This is an independent project with no connection to the vehicle's manufacturer.
