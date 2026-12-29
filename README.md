# Catamaran hydrostatics

A browser app that reads a STEP or IGES file of a dual hull catamaran and calculates its righting moment curve, hydrostatic curves, resistance and motion in waves.

Everything runs on your own computer. Your hull file is not sent anywhere.

## Run it locally

You need a current version of Chrome, Edge, Firefox or Safari, and either Python 3 or Node.js to serve the files.

**Opening `index.html` by double-clicking will not work.** Browsers block the calculation and CAD reader files unless they come from a web server, so start a small one:

1. Unzip the folder.
2. Open a terminal (Command Prompt or PowerShell on Windows) in the folder that holds `index.html`.
3. Run one of these:

   ```
   python -m http.server 8000 --bind 127.0.0.1
   ```

   On macOS or Linux, use `python3` if `python` is not found. On Windows, `py` also works.

   Or, with Node.js (downloads a small server the first time):

   ```
   npx http-server -p 8000 -a 127.0.0.1
   ```

4. Open <http://localhost:8000> in your browser.
5. To stop, press Ctrl+C in the terminal.

No internet connection is needed with the Python option. Offline, the page uses a standard system font instead of Barlow.

## Use it

1. Click **Upload STEP files**, or drop `.step`, `.stp`, `.iges` or `.igs` files on the page. Add up to 6 to compare them. Use the tabs to switch between hulls, and set each hull's draft or displacement, KG and LCG on its own tab.
2. Check the **Bow** label in the 3D view. If the model is the wrong way round, use the buttons under the view: **Swap bow and stern**, **Turn 90°**, **Roll 90°** or **Turn upside down**. If the file holds one hull only, set **Hulls in file** to "One, mirror it" and enter the spacing, both under **Model setup**.
3. Under **Loading**, enter your displacement in kg (or draft in m) and KG, the height of the centre of gravity above the keel. The first values are guesses.
4. Set the speed, wind and sea state.
5. Move the **Heel** slider or press **Play**. Tick G, B and M to show the forces and the metacentre.
6. Under **Roll in real time**, release the boat from an angle or hit it with a gust, then press **Play**.
7. Under **Bow waves and wake**, move the speed slider or press **Speed up**.
8. With two or more hulls open, use **Compare hulls** to see them side by side, at their own loading or at the same displacement.
9. Under **Tables**, use **Download CSV** or **Copy all tables**.

Inputs and uploaded files are not saved. Reloading the page returns to the example hull.

### Preparing the CAD file

- Export the hulls as closed solids, in STEP AP214 or AP242.
- Leave out rigging, fittings and interior parts you don't need. They slow the calculation and can affect the results.
- Units are read from the file. Use **Scale factor** if the length shown is wrong.

## Units

| Quantity | Unit |
|---|---|
| Length, draft, KG, GZ | m |
| Displacement | kg |
| Righting moment | kN·m |
| Resistance | kN (N in the tables) |
| Speed and wind | knots |
| Roll and pitch | degrees |

## Methods and limits

- **Hydrostatics and righting moment:** integrated over the wetted surface of the model. This is quasi-static: at each heel angle the hull is held still while it sinks and trims until it balances. Openings are treated as closed.
- **Resistance:** ITTC 1957 friction with a catamaran form factor, Michell thin-ship wave resistance with interference between the hulls, transom drag and air drag. It is meant for slender, non-planing bare hulls, without rudders, keels or propulsion losses.
- **Roll in real time:** solves roll and heave together with inertia, added water mass and damping. Trim follows its balanced value, the sea is flat, and both sides of the boat are assumed to match. Damping at large angles is approximate.
- **Bow waves and wake:** the steady wave pattern from the same Michell theory as the wave resistance. Breaking waves, spray and the extra rise at the stem are left out.
- **Motions:** linear strip theory in a Bretschneider sea. Values are significant single amplitudes.
- **Max wave height:** the significant wave height at which your roll, pitch or heave limit, or the bridge deck contact limit, is first reached. It is not a survival limit.

Hydrostatics were checked against hand formulas for a box catamaran, and wave resistance against a separate calculation of the same theory. Resistance and motions have not been compared with tank tests or sea trials.

Use this for early design work. Have a naval architect confirm stability before you build or certify.

## Troubleshooting

| Problem | What to do |
|---|---|
| "The calculator could not start" or the page stays on "Loading the example hull" | You opened the file directly. Start the server as shown above. |
| "Address already in use" | Use another port, such as 8080, in both the command and the browser address. |
| "No solid or surface geometry could be read" | Export again as STEP AP214 or AP242, with the hull as a solid. |
| Hull is on its side or backwards | Use the turn buttons under the 3D view. |
| Buoyancy looks far too small | The model may be hollow. Set **Hull skin** to "Hollow, use outer faces". |
| No 3D view | Turn on WebGL or hardware acceleration in the browser. The numbers still work without it. |
| Slow on a detailed hull | Remove small parts from the CAD model and export again. |

## Files

| File | Purpose |
|---|---|
| `index.html` | Page, charts and 3D view |
| `solver.js` | Hydrostatics, resistance and motion calculations |
| `worker.js` | Runs the CAD reader and solver in the background |
| `occt-import-js.js`, `occt-import-js.wasm` | CAD reader, version 0.0.23 |
| `three.min.js` | 3D library, version r128 |
| `licenses/` | Licences for the CAD reader and 3D library |

There is no build step. Edit the files and reload the page.

## Third-party software

- [occt-import-js](https://github.com/kovacsv/occt-import-js), built on Open CASCADE Technology: LGPL 2.1. See `licenses/` for the full terms.
- [three.js](https://threejs.org): MIT.
"# hydrostatics_visualization" 
