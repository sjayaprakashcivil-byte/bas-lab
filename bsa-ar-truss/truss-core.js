/* BSA Lab – Warren truss core (shared by the AR page and the desk/projector page)
   Geometry matches the BSA Lab Kit v0.1 Warren truss: 11 x BAR-100, 7 joints, span 300 mm.
   Units: mm for geometry, N for forces. Tension positive.
   Department of Civil Engineering, MGIT, Hyderabad. */
(function (global) {
  'use strict';

  var H = 86.6; // height of an equilateral panel with 100 mm bars
  var NODES = [
    { id: 'A', x: 0, y: 0 }, { id: 'B', x: 100, y: 0 }, { id: 'C', x: 200, y: 0 }, { id: 'D', x: 300, y: 0 },
    { id: 'E', x: 50, y: H }, { id: 'F', x: 150, y: H }, { id: 'G', x: 250, y: H }
  ];
  var MEMBERS = [[0, 1], [1, 2], [2, 3], [4, 5], [5, 6], [0, 4], [4, 1], [1, 5], [5, 2], [2, 6], [6, 3]]
    .map(function (p) { return { a: p[0], b: p[1], name: NODES[p[0]].id + NODES[p[1]].id }; });
  var DIRS = {
    down: { label: 'Vertical', v: [0, -1] },
    right: { label: 'Horizontal', v: [1, 0] },
    incl: { label: 'Inclined 45°', v: [Math.SQRT1_2, -Math.SQRT1_2] }
  };
  var LOAD_JOINTS = [1, 2, 4, 5, 6]; // B, C, E, F, G (A and D sit on the supports)
  var g = 9.81;

  function clean(v) { return Math.abs(v) < 1e-9 ? 0 : v; }

  function gauss(A, b) {
    var n = b.length, M = A.map(function (r, i) { return r.concat([b[i]]); });
    for (var c = 0; c < n; c++) {
      var p = c;
      for (var r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
      if (Math.abs(M[p][c]) < 1e-10) return null;
      var t = M[c]; M[c] = M[p]; M[p] = t;
      for (r = 0; r < n; r++) {
        if (r === c) continue;
        var f = M[r][c] / M[c][c];
        if (f) for (var k = c; k <= n; k++) M[r][k] -= f * M[c][k];
      }
    }
    return M.map(function (row, i) { return row[n] / row[i]; });
  }

  /* Method of joints for all joints at once: 2j equilibrium equations,
     unknowns = member forces + reactions Ax, Ay (pin at A), Dy (roller at D). */
  function solve(state) {
    var active = [];
    for (var i = 0; i < MEMBERS.length; i++) if (i !== state.removed) active.push(i);
    var m = active.length, j = NODES.length, r = 3;
    var P = state.grams * g / 1000;
    var d = DIRS[state.dir].v;
    var load = { node: state.loadNode, fx: clean(P * d[0]), fy: clean(P * d[1]), P: P };
    var base = { m: m, j: j, r: r, load: load };
    if (m + r < 2 * j) { base.stable = false; return base; }

    var nE = 2 * j, nU = m + r, A = [], b = [];
    for (i = 0; i < nE; i++) { A.push(new Array(nU).fill(0)); b.push(0); }
    active.forEach(function (mi, col) {
      var M = MEMBERS[mi], pa = NODES[M.a], pb = NODES[M.b];
      var L = Math.hypot(pb.x - pa.x, pb.y - pa.y), ux = (pb.x - pa.x) / L, uy = (pb.y - pa.y) / L;
      A[2 * M.a][col] += ux; A[2 * M.a + 1][col] += uy;
      A[2 * M.b][col] -= ux; A[2 * M.b + 1][col] -= uy;
    });
    A[0][m] = 1; A[1][m + 1] = 1; A[2 * 3 + 1][m + 2] = 1;
    b[2 * load.node] -= load.fx; b[2 * load.node + 1] -= load.fy;
    var x = gauss(A, b);
    if (!x) { base.stable = false; return base; }
    var forces = new Array(MEMBERS.length).fill(null);
    active.forEach(function (mi, col) { forces[mi] = clean(x[col]); });
    base.stable = true;
    base.forces = forces;
    base.R = { Ax: clean(x[m]), Ay: clean(x[m + 1]), Dy: clean(x[m + 2]) };
    return base;
  }

  /* Forces acting on one joint, as vectors (for the free-body diagram) */
  function jointForces(res, ji) {
    var out = [];
    MEMBERS.forEach(function (M, mi) {
      if (M.a !== ji && M.b !== ji) return;
      var o = NODES[M.a === ji ? M.b : M.a], p = NODES[ji];
      var L = Math.hypot(o.x - p.x, o.y - p.y), u = [(o.x - p.x) / L, (o.y - p.y) / L];
      var F = res.forces ? res.forces[mi] : null;
      out.push({ kind: 'member', name: M.name, u: u, F: F, removed: mi === res.removedIndex,
        fx: F == null ? 0 : F * u[0], fy: F == null ? 0 : F * u[1] });
    });
    if (res.load.node === ji) out.push({ kind: 'load', name: 'P', fx: res.load.fx, fy: res.load.fy });
    if (res.R) {
      if (ji === 0) {
        if (res.R.Ax) out.push({ kind: 'reaction', name: 'Ax', fx: res.R.Ax, fy: 0 });
        out.push({ kind: 'reaction', name: 'Ay', fx: 0, fy: res.R.Ay });
      }
      if (ji === 3) out.push({ kind: 'reaction', name: 'Dy', fx: 0, fy: res.R.Dy });
    }
    return out;
  }

  function fmt(v) { return (Math.abs(v) < 0.005 ? 0 : v).toFixed(2); }
  function kindOf(F) { return F == null ? 'off' : Math.abs(F) < 0.005 ? 'zero' : F > 0 ? 'tension' : 'compression'; }

  var COLORS = { tension: 0x2f6fd6, compression: 0xd8402f, zero: 0x9aa3ad, off: 0x9aa3ad, joint: 0x3a3f46, sel: 0xf2b705, load: 0x1f8f4e, reaction: 0x7a4bd1 };

  /* ---------- 3D model (works with any THREE r128+, incl. A-Frame's) ---------- */
  function buildModel(THREE) {
    var root = new THREE.Group();
    var model = new THREE.Group(); // in mm, centred on the span
    root.add(model);
    model.position.x = 0;
    var X = function (n) { return new THREE.Vector3(n.x - 150, n.y, 0); };
    var up = new THREE.Vector3(0, 1, 0);

    var memberMeshes = MEMBERS.map(function (M) {
      var a = X(NODES[M.a]), b = X(NODES[M.b]), d = b.clone().sub(a), L = d.length();
      var mesh = new THREE.Mesh(new THREE.CylinderGeometry(1, 1, L, 14), new THREE.MeshLambertMaterial({ color: COLORS.zero }));
      mesh.position.copy(a).add(b).multiplyScalar(0.5);
      mesh.quaternion.setFromUnitVectors(up, d.normalize());
      model.add(mesh);
      return mesh;
    });

    var jointMat = new THREE.MeshLambertMaterial({ color: COLORS.joint });
    NODES.forEach(function (n) {
      var s = new THREE.Mesh(new THREE.SphereGeometry(6, 16, 12), jointMat);
      s.position.copy(X(n));
      model.add(s);
      var lab = makeLabel(THREE, n.id, '#ffffff', 'rgba(30,34,40,0.85)', 30, 15);
      lab.position.copy(X(n)).add(new THREE.Vector3(n.y > 1 ? 0 : (n.x < 1 ? -14 : n.x > 299 ? 14 : 0), n.y > 1 ? 20 : -38, 6));
      model.add(lab);
    });

    // supports: pin under A, roller under D
    var supMat = new THREE.MeshLambertMaterial({ color: 0x6b7280 });
    function pyramid(n) {
      var c = new THREE.Mesh(new THREE.ConeGeometry(14, 22, 4), supMat);
      c.rotation.y = Math.PI / 4;
      c.position.copy(X(n)).add(new THREE.Vector3(0, -6 - 11, 0));
      model.add(c);
    }
    pyramid(NODES[0]); pyramid(NODES[3]);
    var rollerGeo = new THREE.CylinderGeometry(4, 4, 18, 12);
    [-8, 8].forEach(function (dx) {
      var r = new THREE.Mesh(rollerGeo, supMat);
      r.rotation.x = Math.PI / 2;
      r.position.copy(X(NODES[3])).add(new THREE.Vector3(dx, -6 - 22 - 4, 0));
      model.add(r);
    });

    var ring = new THREE.Mesh(new THREE.TorusGeometry(10, 2.2, 10, 28), new THREE.MeshBasicMaterial({ color: COLORS.sel }));
    model.add(ring);

    var dynamic = new THREE.Group();
    model.add(dynamic);
    var memberLabels = [];

    function update(res, state) {
      var Fmax = 1e-9;
      if (res.forces) res.forces.forEach(function (F) { if (F != null) Fmax = Math.max(Fmax, Math.abs(F)); });
      memberMeshes.forEach(function (mesh, i) {
        var F = res.forces ? res.forces[i] : null, k = kindOf(F);
        mesh.visible = i !== state.removed;
        var rad = (k === 'tension' || k === 'compression') ? 2.2 + 4.3 * Math.abs(F) / Fmax : 1.6;
        mesh.scale.set(rad, 1, rad);
        mesh.material.color.setHex(res.stable ? COLORS[k] : COLORS.off);
      });
      ring.position.copy(X(NODES[state.joint]));

      // clear dynamic items
      while (dynamic.children.length) {
        var c = dynamic.children.pop();
        if (c.material && c.material.map) c.material.map.dispose();
      }
      memberLabels = [];
      if (state.showValues && res.stable) {
        MEMBERS.forEach(function (M, i) {
          var F = res.forces[i]; if (F == null) return;
          var k = kindOf(F), a = X(NODES[M.a]), b = X(NODES[M.b]);
          var txt = k === 'zero' ? '0' : fmt(Math.abs(F)) + (k === 'tension' ? ' T' : ' C');
          var col = k === 'tension' ? 'rgba(47,111,214,0.92)' : k === 'compression' ? 'rgba(216,64,47,0.92)' : 'rgba(110,118,128,0.9)';
          var lab = makeLabel(THREE, txt, '#ffffff', col, 46, 17);
          lab.position.copy(a).add(b).multiplyScalar(0.5).add(new THREE.Vector3(0, 0, 9));
          dynamic.add(lab);
        });
      }

      // load arrow (drawn from the joint in the load direction, like a hanging weight)
      var Lp = X(NODES[res.load.node]);
      var ld = new THREE.Vector3(res.load.fx, res.load.fy, 0).normalize();
      var len = 60;
      dynamic.add(new THREE.ArrowHelper(ld, Lp.clone().add(ld.clone().multiplyScalar(8)), len, COLORS.load, 14, 9));
      var pl = makeLabel(THREE, 'P = ' + fmt(res.load.P) + ' N', '#ffffff', 'rgba(31,143,78,0.92)', 56, 17);
      pl.position.copy(Lp).add(ld.clone().multiplyScalar(len + 24)).add(new THREE.Vector3(0, 0, 6));
      dynamic.add(pl);

      // reactions (arrows pushing on the support joints)
      if (res.stable) {
        var R = res.R, Rmax = Math.max(Math.abs(R.Ax), Math.abs(R.Ay), Math.abs(R.Dy), 1e-9);
        var addR = function (ni, fx, fy, name, off) {
          var v = new THREE.Vector3(fx, fy, 0); var mag = v.length(); if (mag < 0.005) return;
          v.normalize();
          var L2 = 25 + 30 * mag / Rmax;
          var head = X(NODES[ni]).add(new THREE.Vector3(0, -40, 0)).add(off || new THREE.Vector3());
          dynamic.add(new THREE.ArrowHelper(v, head.clone().sub(v.clone().multiplyScalar(L2)), L2, COLORS.reaction, 10, 7));
          var lb = makeLabel(THREE, name + ' = ' + fmt(mag) + ' N', '#ffffff', 'rgba(122,75,209,0.92)', 58, 17);
          lb.position.copy(head).sub(v.clone().multiplyScalar(L2 + 14)).add(new THREE.Vector3(0, 0, 6));
          dynamic.add(lb);
        };
        addR(0, 0, R.Ay, 'Ay', new THREE.Vector3(0, -6, 0));
        if (R.Ax) addR(0, R.Ax, 0, 'Ax', new THREE.Vector3(R.Ax > 0 ? -16 : 16, 6, 0));
        addR(3, 0, R.Dy, 'Dy', new THREE.Vector3(0, -12, 0));
      }
    }

    return { root: root, model: model, update: update };
  }

  function makeLabel(THREE, text, fg, bg, wmm, hmm) {
    var c = document.createElement('canvas'), W = 256, Hh = Math.round(256 * hmm / wmm);
    c.width = W; c.height = Hh;
    var x = c.getContext('2d');
    x.fillStyle = bg;
    var r = Hh / 2.6;
    x.beginPath();
    x.moveTo(r, 0); x.lineTo(W - r, 0); x.quadraticCurveTo(W, 0, W, r); x.lineTo(W, Hh - r);
    x.quadraticCurveTo(W, Hh, W - r, Hh); x.lineTo(r, Hh); x.quadraticCurveTo(0, Hh, 0, Hh - r);
    x.lineTo(0, r); x.quadraticCurveTo(0, 0, r, 0); x.fill();
    x.fillStyle = fg;
    x.font = '600 ' + Math.round(Hh * 0.62) + 'px system-ui, -apple-system, Segoe UI, Roboto, sans-serif';
    x.textAlign = 'center'; x.textBaseline = 'middle';
    x.fillText(text, W / 2, Hh / 2 + 1);
    var tex = new THREE.CanvasTexture(c);
    var s = new THREE.Sprite(new THREE.SpriteMaterial({ map: tex, depthTest: false, transparent: true }));
    s.scale.set(wmm, hmm, 1);
    s.renderOrder = 10;
    return s;
  }

  /* ---------- Control panel (same on both pages) ---------- */
  function esc(s) { return String(s).replace(/[&<>"']/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]; }); }

  function panelHTML() {
    var lj = LOAD_JOINTS.map(function (i) { return '<button type="button" class="chip" data-load="' + i + '" id="load-' + NODES[i].id + '">' + NODES[i].id + '</button>'; }).join('');
    var jj = NODES.map(function (n, i) { return '<button type="button" class="chip" data-joint="' + i + '" id="joint-' + n.id + '">' + n.id + '</button>'; }).join('');
    var dd = Object.keys(DIRS).map(function (k) { return '<button type="button" class="seg" data-dir="' + k + '" id="dir-' + k + '">' + DIRS[k].label + '</button>'; }).join('');
    var rm = '<option value="-1">None (all 11 bars)</option>' + MEMBERS.map(function (M, i) { return '<option value="' + i + '">Bar ' + M.name + '</option>'; }).join('');
    return '' +
      '<div class="tc-status" id="tc-status"></div>' +
      '<div class="tc-row"><span class="tc-lab">Load at joint</span><div class="chips">' + lj + '</div></div>' +
      '<div class="tc-row"><span class="tc-lab">Mass</span><div class="tc-slider"><input type="range" id="tc-mass" min="50" max="500" step="50"><output id="tc-mass-out"></output></div></div>' +
      '<div class="tc-row"><span class="tc-lab">Direction</span><div class="segs">' + dd + '</div></div>' +
      '<div class="tc-row"><span class="tc-lab">Remove a bar</span><select id="tc-remove">' + rm + '</select></div>' +
      '<div class="tc-row"><span class="tc-lab">Free-body diagram of joint</span><div class="chips">' + jj + '</div></div>' +
      '<div class="tc-fbd"><svg id="tc-fbd" viewBox="-130 -125 260 250" role="img" aria-label="Free-body diagram of the selected joint"></svg><div class="tc-sum" id="tc-sum"></div></div>' +
      '<label class="tc-check"><input type="checkbox" id="tc-values"> Show force values on the model</label>' +
      '<details class="tc-table"><summary>All member forces</summary><table><thead><tr><th>Bar</th><th>Force (N)</th><th>Nature</th></tr></thead><tbody id="tc-tbody"></tbody></table></details>' +
      '<div class="tc-legend"><span><i class="sw t"></i>Tension</span><span><i class="sw c"></i>Compression</span><span><i class="sw z"></i>Zero force</span><span><i class="sw p"></i>Load</span><span><i class="sw r"></i>Reaction</span></div>';
  }

  function mountPanel(el, state, onChange) {
    el.innerHTML = panelHTML();
    var q = function (s) { return el.querySelector(s); };
    el.addEventListener('click', function (e) {
      var t = e.target.closest('button'); if (!t) return;
      if (t.dataset.load) state.loadNode = +t.dataset.load;
      else if (t.dataset.joint) state.joint = +t.dataset.joint;
      else if (t.dataset.dir) state.dir = t.dataset.dir;
      else return;
      onChange();
    });
    q('#tc-mass').value = state.grams;
    q('#tc-mass').addEventListener('input', function (e) { state.grams = +e.target.value; onChange(); });
    q('#tc-remove').value = String(state.removed);
    q('#tc-remove').addEventListener('change', function (e) { state.removed = +e.target.value; onChange(); });
    q('#tc-values').checked = state.showValues;
    q('#tc-values').addEventListener('change', function (e) { state.showValues = e.target.checked; onChange(); });
  }

  function renderPanel(el, res, state) {
    var q = function (s) { return el.querySelector(s); };
    el.querySelectorAll('[data-load]').forEach(function (b) { b.setAttribute('aria-pressed', +b.dataset.load === state.loadNode); });
    el.querySelectorAll('[data-joint]').forEach(function (b) { b.setAttribute('aria-pressed', +b.dataset.joint === state.joint); });
    el.querySelectorAll('[data-dir]').forEach(function (b) { b.setAttribute('aria-pressed', b.dataset.dir === state.dir); });
    q('#tc-mass-out').textContent = state.grams + ' g  =  ' + fmt(res.load.P) + ' N';

    var st = q('#tc-status');
    if (res.stable) {
      st.className = 'tc-status ok';
      st.textContent = 'm = ' + res.m + ', j = ' + res.j + ', 2j − 3 = ' + (2 * res.j - 3) + '. Perfect frame: stable and statically determinate.';
    } else {
      st.className = 'tc-status bad';
      st.textContent = 'Bar ' + MEMBERS[state.removed].name + ' removed: m = ' + res.m + ' < 2j − 3 = ' + (2 * res.j - 3) + '. Imperfect frame: it is a mechanism and folds. Try it on the kit, then put the bar back.';
    }

    // table
    var rows = MEMBERS.map(function (M, i) {
      var F = res.forces ? res.forces[i] : null, k = kindOf(F);
      var val = i === state.removed ? 'removed' : F == null ? '—' : fmt(Math.abs(F));
      var nat = i === state.removed ? '' : k === 'tension' ? '<span class="pill t">Tension</span>' : k === 'compression' ? '<span class="pill c">Compression</span>' : k === 'zero' ? '<span class="pill z">Zero</span>' : '';
      return '<tr><td>' + esc(M.name) + '</td><td class="num">' + esc(val) + '</td><td>' + nat + '</td></tr>';
    });
    if (res.R) {
      rows.push('<tr class="rx"><td>Ax</td><td class="num">' + fmt(res.R.Ax) + '</td><td>Reaction at A (+ → right)</td></tr>');
      rows.push('<tr class="rx"><td>Ay</td><td class="num">' + fmt(res.R.Ay) + '</td><td>Reaction at A (+ → up)</td></tr>');
      rows.push('<tr class="rx"><td>Dy</td><td class="num">' + fmt(res.R.Dy) + '</td><td>Reaction at D (+ → up)</td></tr>');
    }
    q('#tc-tbody').innerHTML = rows.join('');

    // free-body diagram
    var svg = q('#tc-fbd');
    res.removedIndex = state.removed;
    var parts = [];
    var defs = '<defs>' + ['t', 'c', 'p', 'r', 'z'].map(function (k) {
      return '<marker id="ah-' + k + '" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="f-' + k + '"/></marker>';
    }).join('') + '</defs>';
    var J = NODES[state.joint];
    var items = jointForces(res, state.joint);
    var sx = 0, sy = 0;
    function arrow(x1, y1, x2, y2, k) { return '<line x1="' + x1 + '" y1="' + y1 + '" x2="' + x2 + '" y2="' + y2 + '" class="s-' + k + '" marker-end="url(#ah-' + k + ')"/>'; }
    function label(x, y, txt, k) { return '<text x="' + x + '" y="' + y + '" class="tx-' + k + '" text-anchor="middle" dominant-baseline="middle">' + esc(txt) + '</text>'; }
    items.forEach(function (it) {
      sx += it.fx; sy += it.fy;
      if (it.kind === 'member') {
        var ux = it.u[0], uy = -it.u[1];
        parts.push('<line x1="0" y1="0" x2="' + (ux * 75) + '" y2="' + (uy * 75) + '" class="stub' + (it.removed ? ' gone' : '') + '"/>');
        if (it.removed) { parts.push(label(ux * 100, uy * 100, it.name + ' removed', 'z')); return; }
        if (it.F == null) return;
        var k = kindOf(it.F), kk = k === 'tension' ? 't' : k === 'compression' ? 'c' : 'z';
        if (kk === 't') parts.push(arrow(ux * 16, uy * 16, ux * 72, uy * 72, 't'));
        else if (kk === 'c') parts.push(arrow(ux * 72, uy * 72, ux * 16, uy * 16, 'c'));
        parts.push(label(ux * 100, uy * 100, it.name + ' ' + (kk === 'z' ? '0' : fmt(Math.abs(it.F)) + (kk === 't' ? ' T' : ' C')), kk));
      } else if (it.kind === 'load') {
        var m = Math.hypot(it.fx, it.fy), lx = it.fx / m, ly = -it.fy / m;
        parts.push(arrow(lx * 16, ly * 16, lx * 72, ly * 72, 'p'));
        parts.push(label(lx * 100, ly * 100, 'P ' + fmt(m), 'p'));
      } else {
        var mm = Math.hypot(it.fx, it.fy); if (mm < 0.005) return;
        var rx = it.fx / mm, ry = -it.fy / mm;
        parts.push(arrow(-rx * 72, -ry * 72, -rx * 16, -ry * 16, 'r'));
        parts.push(label(-rx * 98, -ry * 98 + (rx ? -12 : 0), it.name + ' ' + fmt(mm), 'r'));
      }
    });
    parts.push('<circle cx="0" cy="0" r="9" class="jt"/><text x="0" y="1" class="jl" text-anchor="middle" dominant-baseline="middle">' + J.id + '</text>');
    svg.innerHTML = defs + parts.join('');
    q('#tc-sum').innerHTML = res.stable
      ? 'Joint ' + J.id + ':  ΣF<sub>x</sub> = ' + fmt(sx) + ' N,  ΣF<sub>y</sub> = ' + fmt(sy) + ' N'
      : 'No equilibrium is possible while the frame is a mechanism.';
  }

  global.TrussCore = { NODES: NODES, MEMBERS: MEMBERS, DIRS: DIRS, solve: solve, jointForces: jointForces, buildModel: buildModel, mountPanel: mountPanel, renderPanel: renderPanel, fmt: fmt };
})(typeof window !== 'undefined' ? window : globalThis);
