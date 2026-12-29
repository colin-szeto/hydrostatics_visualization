/* Runs STEP import and all calculations off the main thread. */
importScripts('solver.js');
let occt = null; const store = new Map();                // hull id -> { raw, mesh, last, table }

async function readStep(buffer, kind) {
  if (!occt) {
    postMessage({ t: 'progress', msg: 'Loading the CAD reader (8 MB, first time only)' });
    importScripts('occt-import-js.js');
    const res = await fetch('occt-import-js.wasm');
    if (!res.ok) throw new Error('The CAD reader could not be loaded. Check your connection and try again.');
    const rd = res.body.getReader(), parts = []; let n = 0;
    for (;;) { const { done, value } = await rd.read(); if (done) break; parts.push(value); n += value.length; postMessage({ t: 'progress', msg: `Loading the CAD reader, ${(n / 1e6).toFixed(1)} of 7.6 MB` }); }
    occt = await occtimportjs({ wasmBinary: new Uint8Array(await new Blob(parts).arrayBuffer()) });
  }
  postMessage({ t: 'progress', msg: 'Reading the hull surfaces' });
  const r = occt.ReadFile(kind, new Uint8Array(buffer), { linearUnit: 'meter', linearDeflectionType: 'bounding_box_ratio', linearDeflection: 0.0004, angularDeflection: 0.15 });
  if (!r.success || !r.meshes.length) throw new Error('No solid or surface geometry could be read from this file. Export it again as STEP AP214 or AP242 with the hull as a solid.');
  let np = 0, ni = 0; for (const m of r.meshes) { np += m.attributes.position.array.length; ni += m.index.array.length; }
  const P = new Float64Array(np), I = new Uint32Array(ni); let p = 0, i = 0;
  for (const m of r.meshes) { P.set(m.attributes.position.array, p); const o = p / 3; for (const k of m.index.array) I[i++] = k + o; p += m.attributes.position.array.length; }
  return { P, I, bodies: r.meshes.length };
}

onmessage = async ({ data: m }) => {
  try {
    if (m.t === 'drop') { store.delete(m.hid); return; }
    if (m.t === 'step' || m.t === 'sample') {
      const raw = m.t === 'step' ? await readStep(m.buffer, m.kind) : Hydro.sample(); store.set(m.hid, { raw, mesh: null, last: null, table: null });
      postMessage({ t: 'loaded', id: m.id, hid: m.hid, axes: m.t === 'step' ? Hydro.guessAxes(raw.P, raw.I) : { fwd: '+x', up: '+z' } }); return;
    }
    const h = store.get(m.hid); if (!h) return;
    if (m.t === 'prepare') {
      postMessage({ t: 'progress', msg: 'Checking the hull skin' });
      h.last = h.table = h.mesh = null; let mesh = Hydro.prepare(h.raw, m.o), fwd = m.o.fwd;
      if (m.o.auto && Hydro.backwards(mesh)) { fwd = (fwd[0] === '-' ? '+' : '-') + fwd[1]; mesh = Hydro.prepare(h.raw, { ...m.o, fwd }); }
      h.mesh = mesh; postMessage({ t: 'mesh', id: m.id, hid: m.hid, fwd, P: Float32Array.from(mesh.P), I: mesh.I.slice(), bounds: mesh.bounds, wetDeck: mesh.wetDeck, open: mesh.openEdges, openZ: mesh.openZ, used: mesh.used, notes: mesh.notes });
    } else if (m.t === 'analyse' && h.mesh) {
      h.last = Hydro.analyse(h.mesh, m.o); h.table = null; postMessage({ t: 'result', id: m.id, hid: m.hid, r: h.last });
    } else if (m.t === 'cmp' && h.mesh) {
      postMessage({ t: 'cmp', id: m.id, hid: m.hid, r: Hydro.analyse(h.mesh, m.o) });
    } else if (m.t === 'wave' && h.last) {
      const f = Hydro.waveField(h.last.wake, m.U, { nx: 260, ny: 112 }); postMessage({ t: 'wave', id: m.id, r: f }, [f.Z.buffer, f.prof.buffer]);
    } else if (m.t === 'sim' && h.mesh && h.last) {
      if (!h.table) h.table = Hydro.rollTable(h.mesh, h.last);
      postMessage({ t: 'sim', id: m.id, r: Hydro.rollSim(h.table, m.s) });
    } else postMessage({ t: 'error', id: m.id, hid: m.hid, stage: m.t, msg: 'This hull is still being worked out.' });
  } catch (e) { postMessage({ t: 'error', id: m.id, hid: m.hid, stage: m.t, msg: typeof e === 'object' && e && e.message ? e.message : 'The CAD reader stopped on this file.' }); }
};
