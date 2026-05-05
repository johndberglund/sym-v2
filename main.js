import { OrbifoldParser } from './core/OrbifoldParser.js';
import { Projector } from './core/Projector.js';
import { StateManager } from './core/StateManager.js';
import { GeodesicRenderer } from './core/GeodesicRenderer.js';
import { GeometryMath } from './math/GeometryMath.js';
import { GeneratorFactory } from './core/GeneratorFactory.js';
import { INF } from './math/Constants.js';

const parser = new OrbifoldParser();
const state = new StateManager();
const canvas = document.getElementById('mainCanvas');
const ctx = canvas.getContext('2d');

let projector;
let renderer;
let math = new GeometryMath(-1); // Default to Hyperbolic
let hZoom = 1.0; // Global magnification factor
let kVal = 1.0;  // Projection offset (1 = Poincare, 0 = Klein)
let screenOffX = 0; // Horizontal screen pan
let screenOffY = 0; // Vertical screen pan

let isDrawing = false;
let posA = [0, 0]; // Screen coordinates
let posB = [0, 0];
let posA3d = null; // 3D manifold coordinates
let posB3d = null;
let isPanning = false;
let dragStartHomeMat = null;

const statusEl = document.getElementById('geom-type');
const stringEl = document.getElementById('orb-string');
const errorEl = document.getElementById('error-log');
const galleryPanel = document.getElementById('galleryPanel');
const galleryContent = document.getElementById('gallery-content');

function update() {
    const h = parseInt(document.getElementById('handle-in').value) || 0;
    const x = parseInt(document.getElementById('crosscap-in').value) || 0;
    
    const cones = parseNumList(document.getElementById('cone-in').value);
    
    const kaliEl = document.getElementById('kali-in');
    let kalisRaw = kaliEl.value;
    // Auto-prepend asterisk if user starts with a number or ∞
    if (/^[0-9∞]/.test(kalisRaw)) {
        kalisRaw = '*' + kalisRaw;
        kaliEl.value = kalisRaw;
    }
    const kalis = kalisRaw.split('*').slice(1).map(part => parseNumList(part));

    const res = parser.parse(h, x, cones, kalis);
    state.modelOrbifold = res;

    // Update metric math based on detected geometry
    const mVal = { 'H': -1, 'E': 0, 'S': 1 }[res.geometry];
    math = new GeometryMath(mVal);

    // Toggle placeholders to avoid confusion with actual data
    const coneEl = document.getElementById('cone-in');
    const isDefault = (h === 0 && x === 0 && cones.length === 0 && kalis.length === 0);
    coneEl.placeholder = isDefault ? "2, 3, 7" : "";
    kaliEl.placeholder = isDefault ? "*2,3,7 or **" : "";

    // Update UI
    const gMap = { 'H': 'Hyperbolic', 'E': 'Euclidean', 'S': 'Spherical' };
    let geomDisplay = gMap[res.geometry];
    if (res.isFrieze) geomDisplay = "Frieze";
    if (res.isRosette) geomDisplay = "Rosette";

    statusEl.textContent = `${geomDisplay} (χ = ${res.chi.toFixed(4)})`;
    stringEl.textContent = res.string;
    errorEl.textContent = res.isValid ? "" : res.error;

    // 4. Update the Model Fundamental Domain
    const genRes = GeneratorFactory.generate(res);
    state.modelFD = genRes.vertices || [];
    state.modelAtoms = genRes.atoms || [];
    state.yardMats = genRes.yardMats || [];

    draw();
}

function initGallery() {
    galleryContent.innerHTML = '';
    for (const [cat, items] of Object.entries(StateManager.GALLERY)) {
        const sec = document.createElement('div');
        sec.className = 'gallery-section';
        
        const head = document.createElement('div');
        head.className = 'gallery-header';
        head.textContent = cat;
        sec.appendChild(head);

        const grid = document.createElement('div');
        grid.className = 'gallery-grid';
        
        items.forEach(item => {
            const img = document.createElement('img');
            img.className = 'gIcon';
            img.src = `icons/${item.icon}.png`;
            img.title = item.name; // Rollover prompt
            img.onclick = () => selectGalleryItem(item, cat);
            grid.appendChild(img);
        });
        
        sec.appendChild(grid);
        galleryContent.appendChild(sec);
    }
}

function selectGalleryItem(item, category) {
    const nVal = parseInt(document.getElementById('gallery-n').value) || 6;
    // Substitution: 'n' becomes 999999 (Infinity) for Frieze patterns, 
    // or the 'Gallery n' input value for Rosettes and Spherical groups.
    const replaceN = (val) => val === 'n' ? (category === 'Frieze' ? INF : nVal) : val;

    document.getElementById('handle-in').value = item.h;
    document.getElementById('crosscap-in').value = item.x;
    document.getElementById('cone-in').value = item.c.map(replaceN).join(', ');
    document.getElementById('kali-in').value = item.k.map(list => '*' + list.map(replaceN).join(',')).join('');
    
    galleryPanel.style.display = 'none';
    update();
}

function parseNumList(str) {
    return str.split(',').map(s => s.trim() === '∞' ? INF : parseInt(s)).filter(n => !isNaN(n));
}

function draw() {
    if (!projector || !renderer) return;
    ctx.clearRect(0, 0, canvas.width, canvas.height);

    // 1. Draw Disk/Sphere Boundary (Only if not Euclidean)
    if (math.metric !== 0) {
        ctx.beginPath();
        ctx.arc(projector.cx + screenOffX, projector.cy + screenOffY, projector.r * hZoom, 0, Math.PI * 2);
        ctx.strokeStyle = '#ccc';
        ctx.setLineDash([5, 5]);
        ctx.stroke();
        ctx.setLineDash([]);
    }

    const mats = state.yardMats && state.yardMats.length > 0 ? state.yardMats : [[[1,0,0],[0,1,0],[0,0,1]]];

    // 1.5 Draw Model Fundamental Domain (Tracing the identity tile)
    if (state.modelFD && state.modelFD.length > 0) {
        mats.forEach((M, idx) => {
            const viewMat = GeometryMath.multMatMat(state.homeMat, M);
            const vv = state.modelFD.map(p => GeometryMath.multMatVect(viewMat, p));
            
            ctx.beginPath();
            const start = projector.project(vv[0], kVal, hZoom, math.metric);
            ctx.moveTo(start.u, start.v);
            for (let i = 0; i < vv.length; i++) {
                renderer.drawSegment(ctx, vv[i], vv[(i + 1) % vv.length], kVal, hZoom, math.metric);
            }
            if (idx === 0) {
                ctx.strokeStyle = 'rgba(255, 120, 0, 1.0)'; // Solid Orange for Home
                ctx.lineWidth = 2.0;
            } else {
                ctx.strokeStyle = 'rgba(180, 180, 180, 0.6)'; // Light Grey for Yard
                ctx.lineWidth = 1.0;
            }
            ctx.stroke();
        });
    }

    // 2. Render Stored Motifs (Tiled through Home matrix and Yard matrices)
    ctx.lineWidth = 2;
    state.globalMotifs.forEach(motif => {
        if (motif.type === 'line') {
            mats.forEach(M => {
                const viewMat = GeometryMath.multMatMat(state.homeMat, M);
                const P = GeometryMath.multMatVect(viewMat, motif.p1);
                const Q = GeometryMath.multMatVect(viewMat, motif.p2);

                ctx.beginPath();
                const start = projector.project(P, kVal, hZoom, math.metric);
                ctx.moveTo(start.u, start.v);
                renderer.drawSegment(ctx, P, Q, kVal, hZoom, math.metric);
                ctx.strokeStyle = motif.color;
                ctx.stroke();
            });
        }
    });

    // 3. Draw Active Preview
    if (isDrawing && posA3d && posB3d) {
        const invHome = GeometryMath.inverse(state.homeMat, math.metric);
        const P_model = GeometryMath.multMatVect(invHome, posA3d);
        const Q_model = GeometryMath.multMatVect(invHome, posB3d);

        ctx.strokeStyle = 'rgba(0,0,0,0.5)';
        mats.forEach(M => {
            const viewMat = GeometryMath.multMatMat(state.homeMat, M);
            const P = GeometryMath.multMatVect(viewMat, P_model);
            const Q = GeometryMath.multMatVect(viewMat, Q_model);

            ctx.beginPath();
            const start = projector.project(P, kVal, hZoom, math.metric);
            ctx.moveTo(start.u, start.v);
            renderer.drawSegment(ctx, P, Q, kVal, hZoom, math.metric);
            ctx.stroke();
        });
    }
}

function resize() {
    canvas.width = canvas.clientWidth;
    canvas.height = canvas.clientHeight;
    projector = new Projector(
        canvas.width / 2, 
        canvas.height / 2, 
        Math.min(canvas.width, canvas.height) * 0.4,
        screenOffX,
        screenOffY
    );
    renderer = new GeodesicRenderer(projector);
    update();
}

// Listeners
['handle-in', 'crosscap-in', 'cone-in', 'kali-in'].forEach(id => {
    document.getElementById(id).addEventListener('input', update);
});

document.getElementById('btn-inf-cone').onclick = () => {
    const el = document.getElementById('cone-in');
    el.value += (el.value ? ", ∞" : "∞");
    update();
};

document.getElementById('btn-inf-kali').onclick = () => {
    const el = document.getElementById('kali-in');
    const val = el.value.trim();
    if (!val || val === '*') {
        el.value = "*∞";
    } else {
        // Append to existing string; check if we need a comma or a fresh asterisk
        el.value += (val.endsWith('*') ? "∞" : ", ∞");
    }
    update();
};

document.getElementById('btn-gallery').onclick = () => {
    galleryPanel.style.display = galleryPanel.style.display === 'block' ? 'none' : 'block';
};
document.getElementById('gallery-close').onclick = () => galleryPanel.style.display = 'none';

// k-Model Listeners
const kSlider = document.getElementById('k-slider');
const kDisplay = document.getElementById('k-val-display');

kSlider.oninput = () => {
    kVal = parseFloat(kSlider.value);
    kDisplay.textContent = kVal.toFixed(2);
    draw();
};

document.getElementById('k-poincare').onchange = () => { kVal = 1.0; kSlider.value = 1.0; kDisplay.textContent = "1.00"; draw(); };
document.getElementById('k-klein').onchange = () => { kVal = 0.0; kSlider.value = 0.0; kDisplay.textContent = "0.00"; draw(); };

// Zoom Listener
const zoomSlider = document.getElementById('zoom-slider');
const zoomDisplay = document.getElementById('zoom-val-display');
zoomSlider.oninput = () => {
    hZoom = parseFloat(zoomSlider.value);
    zoomDisplay.textContent = hZoom.toFixed(1);
    draw();
};

// Drawing Handlers
canvas.addEventListener('contextmenu', e => e.preventDefault());

canvas.onmousedown = (e) => {
    if (e.button === 1 || e.button === 2) { // Middle or Right click to pan
        isPanning = true;
        posA3d = projector.unproject(e.offsetX, e.offsetY, kVal, math.metric, hZoom, e.shiftKey);
        dragStartHomeMat = state.homeMat;
        return;
    }
    posA = [e.offsetX, e.offsetY];
    posA3d = projector.unproject(e.offsetX, e.offsetY, kVal, math.metric, hZoom, e.shiftKey);
    console.log(`MouseDown: Screen(${posA}) -> 3D(${posA3d ? posA3d.map(n=>n.toFixed(3)) : 'NULL'})`);
    isDrawing = true;
};

canvas.onmousemove = (e) => {
    if (isPanning) {
        const cur3d = projector.unproject(e.offsetX, e.offsetY, kVal, math.metric, hZoom, e.shiftKey);
        if (posA3d && cur3d) {
            const trans = GeneratorFactory.transMat(posA3d, cur3d, math.metric);
            state.homeMat = GeometryMath.multMatMat(trans, dragStartHomeMat);
            draw();
        }
        return;
    }
    if (!isDrawing) return;
    posB = [e.offsetX, e.offsetY];
    posB3d = projector.unproject(e.offsetX, e.offsetY, kVal, math.metric, hZoom, e.shiftKey);
    
    if (posB3d) draw();
};

canvas.onmouseup = (e) => {
    if (e.button === 1 || e.button === 2) {
        isPanning = false;
        // Re-orthonormalize the matrix to prevent floating-point drift over many separate pans
        if (math.metric === 1) {
            const M = state.homeMat;
            const r0 = M[0], r1 = M[1], r2 = M[2];
            
            const len0 = Math.sqrt(r0[0]*r0[0] + r0[1]*r0[1] + r0[2]*r0[2]);
            const n0 = [r0[0]/len0, r0[1]/len0, r0[2]/len0];
            
            const dot10 = r1[0]*n0[0] + r1[1]*n0[1] + r1[2]*n0[2];
            const u1 = [r1[0] - dot10*n0[0], r1[1] - dot10*n0[1], r1[2] - dot10*n0[2]];
            const len1 = Math.sqrt(u1[0]*u1[0] + u1[1]*u1[1] + u1[2]*u1[2]);
            const n1 = [u1[0]/len1, u1[1]/len1, u1[2]/len1];
            
            const n2 = [
                n0[1]*n1[2] - n0[2]*n1[1],
                n0[2]*n1[0] - n0[0]*n1[2],
                n0[0]*n1[1] - n0[1]*n1[0]
            ];
            state.homeMat = [n0, n1, n2];
        }
        return;
    }
    if (!isDrawing || !posA3d || !posB3d) { isDrawing = false; return; }
    // Pull back from Scene Space to Model space using inverse of homeMat
    const invHome = GeometryMath.inverse(state.homeMat, math.metric);
    state.globalMotifs.push({
        type: 'line',
        p1: GeometryMath.multMatVect(invHome, posA3d),
        p2: GeometryMath.multMatVect(invHome, posB3d),
        color: '#000'
    });
    posA = [0, 0]; posB = [0, 0];
    isDrawing = false;
    draw();
};

window.addEventListener('resize', resize);
initGallery();
resize();