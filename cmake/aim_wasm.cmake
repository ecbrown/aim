# cmake/aim_wasm.cmake — WebAssembly (wasm32-wasi) Build & Node.js Verification
# Copyright (C) 2026 Eric C. Brown

find_program(AIM_ZIG_EXECUTABLE NAMES zig)
find_program(AIM_NODE_EXECUTABLE NAMES node)

option(AIM_ENABLE_WASM "Build WebAssembly (wasm32-wasi) browser/node module using Zig cc" ON)

# The data of the molecule menu of docs/playground.html (tools/build_molecule_menu.sh writes it): index.json and, for each
# molecule, its wavefunction, the PySCF Molden file and the stored results.
set(AIM_MOLECULE_DATA_DIR "${PROJECT_SOURCE_DIR}/docs/assets/molecules" CACHE PATH "Data of the playground molecule menu")

if(AIM_ENABLE_WASM AND AIM_ZIG_EXECUTABLE)
    set(AIM_WASM_DIR "${CMAKE_CURRENT_BINARY_DIR}/wasm")
    set(AIM_WASM_MODULE "${AIM_WASM_DIR}/aim.wasm")
    set(_aim_wasm_tu "${AIM_WASM_DIR}/aim_wasm_translation_unit.c")
    file(GENERATE OUTPUT "${_aim_wasm_tu}" CONTENT
         "#include \"aim.c\"\n#include \"${PROJECT_SOURCE_DIR}/src/aim_wasm.c\"\n")

    add_custom_command(
        OUTPUT "${AIM_WASM_MODULE}"
        COMMAND "${CMAKE_COMMAND}" -E make_directory "${AIM_WASM_DIR}"
        COMMAND "${AIM_ZIG_EXECUTABLE}" cc
            -target wasm32-wasi
            -std=c17 -O2 -ffp-contract=off
            -Wall -Wextra -Wpedantic -Werror=vla -Werror
            -DAIM_DISABLE_POSIX -DAIM_DISABLE_DLOPEN -DAIM_DISABLE_PTHREADS
            -mexec-model=reactor
            -Wl,--export-dynamic
            -I "${CMAKE_CURRENT_BINARY_DIR}/hosted"
            "${_aim_wasm_tu}"
            -o "${AIM_WASM_MODULE}"
        DEPENDS
            "${CMAKE_CURRENT_BINARY_DIR}/hosted/aim.c"
            "${PROJECT_SOURCE_DIR}/src/aim_wasm.c"
            "${_aim_wasm_tu}"
        COMMENT "Building WebAssembly module aim.wasm (wasm32-wasi via zig cc)"
        VERBATIM
    )

    add_custom_target(aim_wasm ALL DEPENDS "${AIM_WASM_MODULE}")
    message(STATUS "AIM WebAssembly (wasm32-wasi): enabled (zig=${AIM_ZIG_EXECUTABLE})")

    if(AIM_NODE_EXECUTABLE)
        set(_aim_node_check "${AIM_WASM_DIR}/verify_wasm.mjs")
        file(GENERATE OUTPUT "${_aim_node_check}" CONTENT [==[
/*
 * verify_wasm.js — Node.js WASI Verification Harness for aim.wasm
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

import { readFile } from 'node:fs/promises';
import assert from 'node:assert/strict';
import { WASI } from 'node:wasi';
import { argv, exit } from 'node:process';

const wasmPath = argv[2];
const wasmBytes = await readFile(wasmPath);

const wasi = new WASI({
  version: 'preview1',
  preopens: { '.': '.' }
});

const module = await WebAssembly.compile(wasmBytes);
const instance = await WebAssembly.instantiate(module, wasi.getImportObject());

if (typeof wasi.initialize === 'function') {
  wasi.initialize(instance);
} else if (typeof instance.exports._initialize === 'function') {
  instance.exports._initialize();
}

const ex = instance.exports;
const mem = ex.memory;

function readCString(ptr) {
  const view = new Uint8Array(mem.buffer);
  if (!Number.isInteger(ptr) || ptr <= 0 || ptr >= view.length) throw new Error('invalid string pointer');
  const end = view.indexOf(0, ptr);
  if (end < 0) throw new Error('unterminated WASM string');
  return new TextDecoder().decode(view.subarray(ptr, end));
}

const ver = readCString(ex.aim_wasm_version());
console.log(`aim.wasm version: ${ver}`);

// Run internal C geometry RHF + topology + BK natural-flow basins for H2 (Z={1,1})
const zPtr = ex.aim_wasm_alloc(2 * 8);
const xyzPtr = ex.aim_wasm_alloc(6 * 8);
if (!zPtr || !xyzPtr) throw new Error('geometry allocation failed');
new Float64Array(mem.buffer, zPtr, 2).set([1.0, 1.0]);
new Float64Array(mem.buffer, xyzPtr, 6).set([
  0.0, 0.0, -0.7,
  0.0, 0.0,  0.7
]);

const jsonPtr = ex.aim_wasm_analyze_geometry_to_json(2, zPtr, xyzPtr, 0, 1, 1);
const jsonStr = readCString(jsonPtr);
ex.aim_wasm_free(jsonPtr);
const geometryGraphPtr = ex.aim_wasm_analyze_geometry_report_to_json(2, zPtr, xyzPtr, 0, 1, 0, 1);
const geometryGraphStr = readCString(geometryGraphPtr);
ex.aim_wasm_free(geometryGraphPtr);

const scenePtr = ex.aim_wasm_scene_from_geometry_json(2, zPtr, xyzPtr, 0, 1);
const sceneStr = readCString(scenePtr);
ex.aim_wasm_free(scenePtr);

const dfScenePtr = ex.aim_wasm_scene_from_geometry_mode_json(2, zPtr, xyzPtr, 0, 1, 2);
const dfSceneStr = readCString(dfScenePtr);
ex.aim_wasm_free(dfScenePtr);

ex.aim_wasm_free(zPtr);
ex.aim_wasm_free(xyzPtr);

const res = JSON.parse(jsonStr);
const geometryGraph = JSON.parse(geometryGraphStr);
const scene = JSON.parse(sceneStr);
const dfScene = JSON.parse(dfSceneStr);
console.log(`H2 CPs N,B,R,C=${JSON.stringify(res.counts_nbrc)}, euler=${res.euler}, sum_N=${res.sum_N}, scene_lines=${scene.lines.length}, df_mode=${dfScene.eval_mode}`);

if (res.n_atoms !== 2 || res.counts_nbrc[0] !== 2 || res.counts_nbrc[1] !== 1 || res.euler !== 1) {
  console.error('FAIL: Unexpected H2 Poincare-Hopf topology in aim.wasm');
  exit(1);
}
if (res.graph !== undefined || res.graph_status !== undefined) {
  console.error('FAIL: Legacy basic geometry report unexpectedly includes graph data');
  exit(1);
}
if (geometryGraph.graph_status !== 0 || !Array.isArray(geometryGraph.graph?.paths) ||
    geometryGraph.graph.paths.length < 1 || !Array.isArray(geometryGraph.graph?.slices) ||
    geometryGraph.graph.slices.length < 1 || geometryGraph.graph.contour_status !== 0 ||
    !geometryGraph.graph.slices.some(slice => slice.segments.length > 0)) {
  console.error('FAIL: Explicit H2 geometry graph report lacks bond paths or contours');
  exit(1);
}
if (!(Math.abs(res.sum_N - 2.0) < 0.05) || scene.lines.length < 2) {
  console.error(`FAIL: H2 basin sum ${res.sum_N} or scene lines invalid`);
  exit(1);
}
if (dfScene.eval_mode !== 'df_only' || dfScene.research_grade !== 0 || dfScene.lines.length < 2) {
  console.error(`FAIL: df_only scene metadata or lines invalid (${dfScene.eval_mode}, ${dfScene.research_grade})`);
  exit(1);
}

console.log('PASS: aim.wasm H2 topology and basin sum; explicit geometry report has bond paths and plane contours, while the legacy report stays graph-free.');

// Match the browser's absence of filesystem preopens for both upload formats.
const privateWasi = new WASI({version: 'preview1'});
const imports = privateWasi.getImportObject();
const write = imports.wasi_snapshot_preview1.fd_write;
let privateInstance;
const progress = [];
let pendingProgress = '';
imports.wasi_snapshot_preview1.fd_write = (fd, iovs, count, written) => {
  if (fd !== 2) return write(fd, iovs, count, written);
  const memory = new DataView(privateInstance.exports.memory.buffer);
  let total = 0;
  for (let i = 0; i < count; ++i) {
    const address = memory.getUint32(iovs + i * 8, true);
    const length = memory.getUint32(iovs + i * 8 + 4, true);
    pendingProgress += new TextDecoder().decode(new Uint8Array(memory.buffer, address, length));
    total += length;
  }
  const lines = pendingProgress.split('\n');
  pendingProgress = lines.pop();
  progress.push(...lines.filter(line => line.startsWith('AIM_PROGRESS ')));
  memory.setUint32(written, total, true);
  return 0;
};
privateInstance = await WebAssembly.instantiate(module, imports);
privateWasi.initialize(privateInstance);
const fx = privateInstance.exports;
const reports = [];
const k3Path = argv.slice(3).find(path => path.endsWith('k3_shoulder_proton.wfx'));
for (const path of argv.slice(3).filter(path => path !== k3Path)) {
  let bytes = await readFile(path);
  if (path.endsWith('.wfn'))
    bytes = Buffer.concat([Buffer.from('From test optical fixture\r\nReceived: fixture\r\n\r\n'), bytes]);
  const input = fx.aim_wasm_alloc(bytes.length + 1);
  const out = fx.aim_wasm_alloc(4);
  assert(input && out);
  new Uint8Array(fx.memory.buffer, input, bytes.length).set(bytes);
  progress.length = 0;
  const json = fx.aim_wasm_analyze_wfx_report_progress(input, 0, out);
  const wfx = new DataView(fx.memory.buffer).getUint32(out, true);
  const decode = ptr => {
    const v = new Uint8Array(fx.memory.buffer), end = v.indexOf(0, ptr);
    assert(ptr && end >= ptr);
    return new TextDecoder().decode(v.subarray(ptr, end));
  };
  const report = JSON.parse(decode(json));
  const augmented = decode(wfx);
  assert.equal(report.cp_status, 0);
  assert.equal(report.graph_status, 0);
  assert.deepEqual(report.counts_nbrc, [3,2,0,0]);
  assert.equal(report.graph.paths.length, 2);
  assert.equal(report.graph.atoms.length, 3);
  assert.equal(report.cps.length, 5);
  assert.ok(report.cps.every(cp => cp.rank === 3 && Number.isFinite(cp.laplacian)));
  assert.equal(report.graph.lone_pair_status, 0);
  const pairs = report.graph.lone_pair_candidates;
  assert.equal(pairs.length, 2);
  const oxygen = report.graph.atoms[0];
  assert.equal(oxygen.Z, 8);
  assert.ok(pairs.every(pair => pair.atom_index === 0 && pair.negative_laplacian > 0 && pair.xyz[2] > oxygen.xyz[2]));
  assert.ok(pairs[0].xyz[0] * pairs[1].xyz[0] < 0);
  assert.ok(Math.abs(pairs[0].xyz[0] + pairs[1].xyz[0]) < 1e-6);
  const slices = report.graph.slices;
  assert.equal(report.graph.contour_status, 0);
  const mirrorSlices = slices.filter(slice => slice.kind === 'mirror' || slice.kind === 'sampled_mirror');
  assert.equal(mirrorSlices.length, 2);
  assert.equal(report.graph.basin_status.code, 0);
  assert.equal(report.graph.basin_status.status, 'owners_sampled');
  assert.equal(report.graph.basin_attractors.length, 3);
  assert.ok(mirrorSlices.some(slice => slice.label.startsWith('molecular plane')));
  assert.ok(mirrorSlices.some(slice => slice.label.startsWith('perpendicular-bisector plane')));
  for (const slice of mirrorSlices) {
    assert.equal(slice.basin_section.rows, 97);
    assert.equal(slice.basin_section.columns, 97);
    assert.equal(slice.basin_section.order, 'v-major');
    assert.equal(slice.basin_section.owners.length, 97 * 97);
    assert.ok(slice.basin_section.owners.some(owner => owner !== null));
    assert.ok(slice.basin_section.owners.every(owner => owner === null ||
      (Number.isInteger(owner) && owner >= 0 && owner < report.graph.basin_attractors.length)));
  }
  assert.equal(report.graph.ias_status, 0);
  assert.ok(report.graph.meshes.length > 0);
  for (const mesh of report.graph.meshes) {
    assert.ok(mesh.verts.length > 0);
    assert.ok(mesh.tris.length > 0);
    assert.ok(mesh.tris.every(triangle => triangle.length === 3 &&
      triangle.every(vertex => Number.isInteger(vertex) && vertex >= 0 && vertex < mesh.verts.length)));
  }
  assert.ok(slices.some(slice => slice.kind !== 'saddle' &&
    [-1, 0, 1].every(sign => slice.negative_laplacian_segments.some(([level]) => Math.sign(level) === sign))));
  assert.equal(slices.filter(slice => slice.kind === 'saddle').length, 2);
  for (const slice of slices) {
    assert.ok(slice.segments.length > 0);
    if (slice.kind !== 'saddle') continue;
    assert.equal(report.cps[slice.cp_index].signature, -1);
    assert.deepEqual(slice.origin, report.cps[slice.cp_index].xyz);
    assert.ok(Math.abs(slice.reference - report.cps[slice.cp_index].rho) < 1e-8);
    assert.ok(slice.segments.some(([level]) => level < slice.reference));
    assert.ok(slice.segments.some(([level]) => level > slice.reference));
  }
  for (const stage of ['reading', 'topology', 'graph', 'basins', 'lone_pairs', 'contours', 'saving'])
    assert.ok(progress.some(line => line.startsWith('AIM_PROGRESS ' + stage + ' ')), stage);
  assert.ok(progress.includes('AIM_PROGRESS contours 1.000000 ' + slices.length + ' ' + slices.length));
  assert.ok(augmented.includes('<AIM Critical Points>'));
  assert.equal(augmented.match(/<End of WFX File>/g).length, 1);
  const replay = fx.aim_wasm_analyze_wfx_to_json(wfx, 0);
  const basicReport = JSON.parse(decode(replay));
  assert.deepEqual(basicReport.counts_nbrc, report.counts_nbrc);
  assert.equal(basicReport.graph, undefined);
  assert.equal(basicReport.graph_status, undefined);
  reports.push(report);
  for (const ptr of [replay,wfx,json,out,input]) fx.aim_wasm_free(ptr);
}
assert.equal(reports.length, 2);
for (let i = 0; i < reports[0].cps.length; ++i)
  assert.ok(Math.abs(reports[0].cps[i].rho - reports[1].cps[i].rho) < 1e-5);
console.log('PASS: WFX and WFN water reports with two oxygen lone-pair candidates, signed Laplacian contours, and augmented WFX replay.');

// A single s Gaussian with exponent 0.5 has rho proportional to exp(-r^2).
// Its Laplacian is (4r^2 - 6)rho, hence the zero contour has radius sqrt(1.5).
const gaussian = Buffer.from(`
<Keywords>GTO</Keywords>
<Number of Nuclei>1</Number of Nuclei>
<Number of Primitives>1</Number of Primitives>
<Number of Occupied Molecular Orbitals>1</Number of Occupied Molecular Orbitals>
<Number of Electrons>1</Number of Electrons>
<Nuclear Charges>1</Nuclear Charges>
<Nuclear Cartesian Coordinates>0 0 0</Nuclear Cartesian Coordinates>
<Primitive Centers>1</Primitive Centers>
<Primitive Types>1</Primitive Types>
<Primitive Exponents>0.5</Primitive Exponents>
<Molecular Orbital Occupation Numbers>1</Molecular Orbital Occupation Numbers>
<Molecular Orbital Primitive Coefficients>
<MO Number>1</MO Number>
0.4237772081237576
</Molecular Orbital Primitive Coefficients>
<End of WFX File>
\0`);
const gaussianPtr = fx.aim_wasm_alloc(gaussian.length);
const gaussianWfxPtr = fx.aim_wasm_alloc(4);
assert.ok(gaussianPtr && gaussianWfxPtr);
new Uint8Array(fx.memory.buffer, gaussianPtr, gaussian.length).set(gaussian);
const gaussianReportPtr = fx.aim_wasm_analyze_wfx_report_progress(gaussianPtr, 0, gaussianWfxPtr);
const gaussianView = new Uint8Array(fx.memory.buffer);
assert.ok(gaussianReportPtr);
const gaussianEnd = gaussianView.indexOf(0, gaussianReportPtr);
assert.ok(gaussianEnd > gaussianReportPtr);
const gaussianReport = JSON.parse(new TextDecoder().decode(gaussianView.subarray(gaussianReportPtr, gaussianEnd)));
const emittedWfx = new DataView(fx.memory.buffer).getUint32(gaussianWfxPtr, true);
for (const ptr of [emittedWfx, gaussianReportPtr, gaussianWfxPtr, gaussianPtr]) fx.aim_wasm_free(ptr);
assert.equal(gaussianReport.graph.contour_status, 0);
assert.deepEqual(gaussianReport.graph.lone_pair_candidates, []);
const segments = gaussianReport.graph.slices[0].negative_laplacian_segments;
const zeros = segments.filter(([level]) => level === 0);
assert.ok(zeros.length > 20);
for (const [,a,b] of zeros) {
  assert.ok(Math.abs(Math.hypot(...a) - Math.sqrt(1.5)) < 0.02);
  assert.ok(Math.abs(Math.hypot(...b) - Math.sqrt(1.5)) < 0.02);
}
const radiiAt = level => segments.filter(([value]) => value === level).flatMap(([,a,b]) => [Math.hypot(...a), Math.hypot(...b)]);
const concentrated = radiiAt(0.03), depleted = radiiAt(-0.03);
assert.ok(concentrated.length && concentrated.every(r => r < Math.sqrt(1.5)));
assert.ok(depleted.length && depleted.every(r => r > Math.sqrt(1.5)));
console.log('PASS: signed Laplacian contours straddle the analytic zero sphere of an s Gaussian.');

// CONVENTIONS.md K3: He with a proton on the slope of its maximum. The proton owns no maximum, so it has no basin: the
// basin of He holds it and carries its charge, and the row of the proton stays empty.
if (k3Path) {
  const k3Bytes = await readFile(k3Path);
  const analyze = (mode, entry) => {
    const input = fx.aim_wasm_alloc(k3Bytes.length + 1);
    assert.ok(input);
    new Uint8Array(fx.memory.buffer, input, k3Bytes.length).set(k3Bytes);
    new Uint8Array(fx.memory.buffer)[input + k3Bytes.length] = 0;
    const json = entry === 'to_json' ? fx.aim_wasm_analyze_wfx_to_json(input, mode)
                                      : fx.aim_wasm_analyze_wfx_report_progress(input, mode, fx.aim_wasm_alloc(4));
    const view = new Uint8Array(fx.memory.buffer);
    const result = JSON.parse(new TextDecoder().decode(view.subarray(json, view.indexOf(0, json))));
    for (const ptr of [json, input]) fx.aim_wasm_free(ptr);
    return result;
  };
  // mode 2: one adaptive ray integration per nucleus that owns a maximum, with the BIE
  const rays = analyze(2, 'to_json');
  assert.equal(rays.counts_nbrc[0], 1);
  assert.equal(rays.atoms.length, 2);
  const [hostRow, protonRow] = rays.atoms;
  assert.ok(Math.abs(hostRow.Z - 3) < 1e-12 && Math.abs(hostRow.N - 2) < 5e-3 && Math.abs(hostRow.q - (3 - hostRow.N)) < 1e-9);
  assert.equal(hostRow.host_basin, undefined);
  assert.ok(protonRow.atom === 2 && protonRow.Z === 0 && protonRow.N === 0 && protonRow.q === 0 && protonRow.E_BIE === 0);
  assert.equal(protonRow.host_basin, 1);
  // mode 1: one row per maximum
  const attractors = analyze(1, 'report');
  assert.equal(attractors.atoms.length, 1);
  assert.ok(Math.abs(attractors.atoms[0].Z - 3) < 1e-12);
  assert.ok(Math.abs(attractors.atoms[0].q - (3 - attractors.atoms[0].N)) < 1e-9);
  console.log('PASS: a nucleus without a maximum is held by the basin that contains it: He1+H2 carries Z=3, the proton row is empty.');
}
]==])

        add_test(
            NAME c_wasm_node
            COMMAND "${AIM_NODE_EXECUTABLE}" "${_aim_node_check}" "${AIM_WASM_MODULE}"
                    "${PROJECT_SOURCE_DIR}/tests/data/h2o_rhf_631gs.wfx"
                    "${PROJECT_SOURCE_DIR}/tests/data/h2o_rhf_631gs.wfn"
                    "${PROJECT_SOURCE_DIR}/tests/data/k3_shoulder_proton.wfx"
        )
        set_tests_properties(c_wasm_node PROPERTIES LABELS "c;wasm" TIMEOUT 240)

        set(_aim_menu_check "${AIM_WASM_DIR}/verify_molecule_menu.mjs")
        file(GENERATE OUTPUT "${_aim_menu_check}" CONTENT [==[
/*
 * verify_molecule_menu.mjs — every entry of the molecule menu of docs/playground.html loads, and its stored results agree
 * with a new analysis by aim.wasm
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

import { readFile } from 'node:fs/promises';
import { existsSync } from 'node:fs';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
import { WASI } from 'node:wasi';
import { argv, exit } from 'node:process';

const [wasmPath, dataDir, pagePath, enginePath] = argv.slice(2);
if (!existsSync(dataDir + '/index.json')) {
  console.error('SKIP: no molecule menu data in ' + dataDir + ' (tools/build_molecule_menu.sh writes it)');
  exit(77);
}
const module = await WebAssembly.compile(await readFile(wasmPath));

// The page's own rule of agreement, so that the test and the page cannot say different things. Its tolerance is the one
// the browser engine integrates to.
const page = await readFile(pagePath, 'utf8');
const toleranceLine = page.match(/^const browserPopulationTolerance=(.+);$/m);
const compareSource = page.match(/^function compareWithStored\(stored,fresh\)\{[\s\S]*?^\}$/m);
assert.ok(toleranceLine && compareSource, 'the page states how a new analysis is compared with the stored results');
const browserTolerance = Number(toleranceLine[1]);
const engineTolerance = (await readFile(enginePath, 'utf8')).match(/aim_integrate_density_basins\(ctx, wfn, &opt, ([^,]+),/);
assert.equal(browserTolerance, Number(engineTolerance?.[1]), 'browserPopulationTolerance of the page');
const compareWithStored = new Function('browserPopulationTolerance',
  compareSource[0] + '\nreturn compareWithStored;')(browserTolerance);

// What the worker of the page does for a wavefunction with "compute atomic basin populations".
async function analyze(bytes) {
  const wasi = new WASI({version: 'preview1'});
  const instance = await WebAssembly.instantiate(module, wasi.getImportObject());
  wasi.initialize(instance);
  const fx = instance.exports;
  const input = fx.aim_wasm_alloc(bytes.length + 1), saved = fx.aim_wasm_alloc(4);
  assert.ok(input && saved);
  new Uint8Array(fx.memory.buffer, input, bytes.length).set(bytes);
  new Uint8Array(fx.memory.buffer)[input + bytes.length] = 0;
  const json = fx.aim_wasm_analyze_wfx_report_progress(input, 1, saved);
  const view = new Uint8Array(fx.memory.buffer);
  return JSON.parse(new TextDecoder().decode(view.subarray(json, view.indexOf(0, json))));
}

const index = JSON.parse(await readFile(dataDir + '/index.json', 'utf8'));
assert.equal(index.format, 'aim-molecule-index');
assert.equal(index.schema, 1);
const entries = index.groups.flatMap(group => {
  assert.ok(group.question.length > 0 && group.molecules.length > 0);
  return group.molecules;
});
assert.ok(entries.length > 0);
assert.equal(new Set(entries.map(entry => entry.id)).size, entries.length, 'menu ids are unique');
for (const entry of entries) {
  const files = {};
  for (const [kind, suffix] of [['results', '.results.json'], ['wfx', '.wfx'], ['molden', '.molden']]) {
    const file = entry.files[kind];
    assert.equal(file.path, entry.id + suffix);
    files[kind] = await readFile(dataDir + '/' + file.path);
    assert.equal(files[kind].length, file.bytes, file.path);
    assert.equal(createHash('sha256').update(files[kind]).digest('hex'), file.sha256, file.path);
  }
  assert.ok(files.molden.toString('utf8', 0, 64).startsWith('[Molden Format]'), entry.id);

  const stored = JSON.parse(files.results.toString('utf8'));
  assert.equal(stored.format, 'aim-molecule-results');
  assert.equal(stored.schema, 1);
  assert.equal(stored.id, entry.id);
  for (const key of ['method', 'basis', 'geometry_source', 'point_group', 'wavefunction_program', 'version', 'command'])
    assert.ok(stored[key].length > 0, entry.id + ': ' + key);
  assert.ok(Number.isFinite(stored.scf_energy_hartree) && stored.population_tolerance > 0, entry.id);
  const [n, b, r, c] = stored.counts_nbrc;
  assert.equal(stored.euler, n - b + r - c, entry.id);
  assert.equal(stored.cps.length, n + b + r + c, entry.id);
  assert.ok(Math.abs(stored.sum_N - stored.atoms.reduce((sum, atom) => sum + atom.N, 0)) < 1e-9, entry.id);
  assert.ok(Math.abs(stored.sum_N - stored.nelec_ref) < 5e-3, entry.id + ': electrons of the stored basins');
  if (stored.bie_status === 'available') {
    assert.ok(stored.atoms.every(atom => Number.isFinite(atom.E_BIE)), entry.id);
    assert.ok(Math.abs(stored.sum_E_BIE - stored.atoms.reduce((sum, atom) => sum + atom.E_BIE, 0)) < 1e-8, entry.id);
    // the energy closure tolerance that aim verify --audit stated for this molecule
    assert.ok(stored.bie_partition.length > 0, entry.id + ': partition of the basin energies');
    assert.ok(stored.energy_tolerance_hartree > 0 &&
      Math.abs(stored.sum_E_BIE - stored.scf_energy_hartree) < stored.energy_tolerance_hartree,
      entry.id + ': basin energies and SCF energy');
  } else {
    assert.ok(stored.atoms.every(atom => atom.E_BIE === null) && stored.sum_E_BIE === null, entry.id);
  }

  const fresh = await analyze(files.wfx);
  assert.equal(fresh.cp_status, 0, entry.id);
  assert.equal(fresh.cp_warning, false, entry.id);
  assert.equal(fresh.basin_status, 0, entry.id);
  assert.equal(fresh.graph_status, 0, entry.id);
  assert.equal(fresh.n_atoms, stored.n_atoms, entry.id);
  assert.ok(Math.abs(fresh.nelec_ref - stored.nelec_ref) < 1e-6, entry.id);
  assert.deepEqual(fresh.counts_nbrc, stored.counts_nbrc, entry.id);
  assert.equal(fresh.euler, stored.euler, entry.id);
  assert.equal(fresh.cps.length, stored.cps.length, entry.id);
  const unmatched = new Set(fresh.cps.keys());
  for (const cp of stored.cps) {
    const found = [...unmatched].find(i => fresh.cps[i].rank === cp.rank && fresh.cps[i].signature === cp.signature &&
      Math.hypot(...cp.xyz.map((x, k) => x - fresh.cps[i].xyz[k])) < 1e-4);
    assert.ok(found !== undefined, entry.id + ': stored critical point at ' + cp.xyz.join(' '));
    assert.ok(Math.abs(fresh.cps[found].rho - cp.rho) <= 1e-6 * Math.max(1, cp.rho), entry.id + ': density at it');
    unmatched.delete(found);
  }
  assert.deepEqual(fresh.graph.atoms.map(atom => atom.Z), stored.graph.atoms.map(atom => atom.Z), entry.id);
  assert.equal(fresh.graph.paths.length, stored.graph.paths.length, entry.id + ': bond paths');
  assert.equal(fresh.atoms.length, stored.atoms.length, entry.id);
  let largest = 0;
  stored.atoms.forEach((atom, i) => {
    const other = atom.atom > 0 ? fresh.atoms.find(candidate => candidate.atom === atom.atom) : fresh.atoms[i];
    assert.ok(other && other.Z === atom.Z, entry.id + ': basin ' + (i + 1));
    largest = Math.max(largest, Math.abs(other.N - atom.N));
  });
  const limit = browserTolerance + stored.population_tolerance;
  assert.ok(largest <= limit, entry.id + ': populations differ by ' + largest + ' e, more than ' + limit);
  assert.match(compareWithStored(stored, fresh), /^The new analysis has the same critical-point counts/);
  console.log('PASS: ' + entry.id + ' (' + stored.counts_nbrc.join(',') + '), largest population difference ' +
    largest.toFixed(5) + ' e of ' + limit.toFixed(5) + ' e allowed');
}
console.log('PASS: ' + entries.length + ' entries of the molecule menu load and agree with a new analysis');
]==])

        add_test(
            NAME c_molecule_menu_node
            COMMAND "${AIM_NODE_EXECUTABLE}" "${_aim_menu_check}" "${AIM_WASM_MODULE}" "${AIM_MOLECULE_DATA_DIR}"
                    "${PROJECT_SOURCE_DIR}/docs/playground.html" "${PROJECT_SOURCE_DIR}/src/aim_wasm.c"
        )
        set_tests_properties(c_molecule_menu_node PROPERTIES LABELS "c;wasm" TIMEOUT 1800)
    endif()
else()
    message(STATUS "AIM WebAssembly (wasm32-wasi): disabled (zig=${AIM_ZIG_EXECUTABLE})")
endif()
