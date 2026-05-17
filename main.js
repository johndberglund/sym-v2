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
let appMode = 'draw'; // 'draw' or 'edit'
let morphMode = false;
let hZoom = 1.0; // Global magnification factor
let kVal = 1.0;  // Projection offset (1 = Poincare, 0 = Klein)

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

function shiftFriezeModel(genRes, geometry) {
    if (geometry !== 'F' || !genRes.vertices || genRes.vertices.length === 0) return;
    let minY = Infinity;
    for (let p of genRes.vertices) {
        if (p[2] < minY) minY = p[2];
    }
    if (Math.abs(minY) > 1e-5) {
        const dy = -minY;
        const T = [[1, 0, 0], [0, 1, 0], [dy, 0, 1]];
        const Tinv = [[1, 0, 0], [0, 1, 0], [-dy, 0, 1]];
        
        const applyT = (pts) => pts ? pts.map(p => GeometryMath.multMatVect(T, p)) : pts;
        
        genRes.vertices = applyT(genRes.vertices);
        if (genRes.modelFDFill) genRes.modelFDFill = applyT(genRes.modelFDFill);
        if (genRes.modelFDSegments) {
            genRes.modelFDSegments = genRes.modelFDSegments.map(seg => [
                GeometryMath.multMatVect(T, seg[0]), 
                GeometryMath.multMatVect(T, seg[1])
            ]);
        }
        if (genRes.atoms) genRes.atoms = genRes.atoms.map(applyT);
        if (genRes.paramPts) {
            genRes.paramPts = genRes.paramPts.map(ptArr => {
                if (!ptArr) return ptArr;
                return [
                    GeometryMath.multMatVect(T, ptArr[0]), 
                    GeometryMath.multMatVect(T, ptArr[1]), 
                    ptArr[2]
                ];
            });
        }
        if (genRes.modelFDCent) genRes.modelFDCent = GeometryMath.multMatVect(T, genRes.modelFDCent);
        
        const conjugate = (M) => GeometryMath.multMatMat(T, GeometryMath.multMatMat(M, Tinv));
        if (genRes.yardMats) genRes.yardMats = genRes.yardMats.map(conjugate);
        if (genRes.townMats) genRes.townMats = genRes.townMats.map(conjugate);
    }

    // Force Frieze to have only one parameter segment, along the blue line.
    if (genRes.paramPts && genRes.paramPts.length > 1) {
        let firstIndex = -1;
        let firstParam = null;
        
        // Frieze width is always represented by stepEdge type 11
        for (let i = 1; i < genRes.paramPts.length; i++) {
            if (genRes.paramPts[i] && genRes.structure.stepEdges[i] === 11) {
                firstIndex = i;
                firstParam = genRes.paramPts[i];
                break;
            }
        }
        
        // Fallback in case stepEdge 11 isn't found
        if (!firstParam) {
            for (let i = 1; i < genRes.paramPts.length; i++) {
                if (genRes.paramPts[i]) {
                    firstIndex = i;
                    firstParam = genRes.paramPts[i];
                    break;
                }
            }
        }

        if (firstParam) {
            const P = firstParam[0];
            const Q = firstParam[1];
            const dist = Math.sqrt(Math.pow(Q[1] - P[1], 2) + Math.pow(Q[2] - P[2], 2));
            
            for (let i = 1; i < genRes.paramPts.length; i++) {
                if (i === firstIndex) {
                    genRes.paramPts[i] = [[1, 0, 0], [1, dist, 0], firstParam[2]];
                } else {
                    genRes.paramPts[i] = null;
                }
            }
        }
    }
}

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

    let isNewOrbifold = false;
    if (!morphMode && (!state.modelOrbifold || state.modelOrbifold.string !== res.string)) {
        state.globalMotifs = [];
        isNewOrbifold = true;
    }

    state.modelOrbifold = res;

    // Update metric math based on detected geometry
    const mVal = { 'H': -1, 'E': 0, 'S': 1, 'F': 0, 'R': 0 }[res.geometry];
    math = new GeometryMath(mVal);

    // Toggle placeholders to avoid confusion with actual data
    const coneEl = document.getElementById('cone-in');
    const isDefault = (h === 0 && x === 0 && cones.length === 0 && kalis.length === 0);
    coneEl.placeholder = isDefault ? "2, 3, 7" : "";
    kaliEl.placeholder = isDefault ? "*2,3,7 or **" : "";

    // Update UI
    const gMap = { 'H': 'Hyperbolic', 'E': 'Euclidean', 'S': 'Spherical', 'F': 'Frieze', 'R': 'Rosette' };
    let geomDisplay = gMap[res.geometry];

    statusEl.textContent = `${geomDisplay} (χ = ${res.chi.toFixed(4)})`;
    stringEl.textContent = res.string;
    errorEl.textContent = res.isValid ? "" : res.error;

    // 4. Update the Model Fundamental Domain
    const genRes = GeneratorFactory.generate(res);
    shiftFriezeModel(genRes, res.geometry);

    state.modelFD = genRes.vertices || [];
    state.modelFDFill = genRes.modelFDFill || genRes.vertices || [];
    state.modelFDSegments = genRes.modelFDSegments || [];
    state.modelAtoms = genRes.atoms || [];
    state.yardMats = genRes.yardMats || [];
    state.townMats = genRes.townMats || [];
    state.paramPts = genRes.paramPts || [];
    state.modelStructure = genRes.structure;
    state.modelFDCent = genRes.modelFDCent || [1, 0, 0];

    // Shift the camera (homeMat) to center the newly created Model FD on screen,
    // leaving the actual Model Space completely untouched!
    if (isNewOrbifold) {
        if (res.geometry === 'F' || res.geometry === 'R') {
            state.homeMat = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
        } else {
            state.homeMat = GeneratorFactory.transMat(state.modelFDCent, [1, 0, 0], math.metric);
        }
    }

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
        ctx.arc(projector.cx, projector.cy, projector.r * hZoom, 0, Math.PI * 2);
        ctx.strokeStyle = '#ccc';
        ctx.setLineDash([5, 5]);
        ctx.stroke();
        ctx.setLineDash([]);
    }

    const mats = state.townMats && state.townMats.length > 0 ? state.townMats : [[[1,0,0],[0,1,0],[0,0,1]]];

    const drawScene = (matsSubset, zPass) => {
        // 1.5 Draw Town Fundamental Domains
        if (state.modelFD && state.modelFD.length > 0) {
            matsSubset.forEach((M) => {
                const isHomeFD = (M === mats[0]);
                const viewMat = GeometryMath.multMatMat(state.homeMat, M);
                const vvFill = state.modelFDFill.map(p => GeometryMath.multMatVect(viewMat, p));
                
                ctx.beginPath();
                const start = projector.project(vvFill[0], kVal, hZoom, math.metric);
                if (start) {
                    ctx.moveTo(start.u, start.v);
                    for (let i = 0; i < vvFill.length; i++) {
                        renderer.drawSegment(ctx, vvFill[i], vvFill[(i + 1) % vvFill.length], kVal, hZoom, math.metric, 0);
                    }
                    if (isHomeFD) {
                        ctx.fillStyle = 'rgba(245, 245, 220, 1.0)';
                        ctx.fill();
                    }
                }
                
                ctx.beginPath();
                if (state.modelFDSegments) {
                    for (let i = 0; i < state.modelFDSegments.length; i++) {
                        let P = GeometryMath.multMatVect(viewMat, state.modelFDSegments[i][0]);
                        let Q = GeometryMath.multMatVect(viewMat, state.modelFDSegments[i][1]);
                        let pProj = projector.project(P, kVal, hZoom, math.metric);
                        if (pProj) {
                            ctx.moveTo(pProj.u, pProj.v);
                            renderer.drawSegment(ctx, P, Q, kVal, hZoom, math.metric, 0);
                        }
                    }
                }
                if (isHomeFD) {
                    ctx.strokeStyle = 'rgba(0, 0, 0, 1.0)';
                    ctx.lineWidth = 2.0;
                } else {
                    ctx.strokeStyle = 'rgba(180, 180, 180, 0.6)';
                    ctx.lineWidth = 1.0;
                }
                ctx.stroke();
            });

            // 1.6 Draw completely Fixed Model FD on top (using no matrix)
            if (zPass >= 0) {
                ctx.beginPath();
                const startModel = projector.project(state.modelFDFill[0], kVal, hZoom, math.metric);
                if (startModel) {
                    ctx.moveTo(startModel.u, startModel.v);
                    for (let i = 0; i < state.modelFDFill.length; i++) {
                        renderer.drawSegment(ctx, state.modelFDFill[i], state.modelFDFill[(i + 1) % state.modelFDFill.length], kVal, hZoom, math.metric, 0);
                    }
                    ctx.fillStyle = 'rgba(255, 0, 0, 0.2)'; // Light Red highlight
                    ctx.fill();
                }
                
                ctx.beginPath();
                if (state.modelFDSegments) {
                    for (let i = 0; i < state.modelFDSegments.length; i++) {
                        let pProj = projector.project(state.modelFDSegments[i][0], kVal, hZoom, math.metric);
                        if (pProj) {
                            ctx.moveTo(pProj.u, pProj.v);
                            renderer.drawSegment(ctx, state.modelFDSegments[i][0], state.modelFDSegments[i][1], kVal, hZoom, math.metric, 0);
                        }
                    }
                }
                ctx.strokeStyle = 'rgba(255, 0, 0, 1.0)'; // Red outline
                ctx.lineWidth = 3.0;
                ctx.stroke();
            }
        }

        // 2. Render Stored Motifs (Tiled through ALL Town matrices, relying on zPass)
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
                    renderer.drawSegment(ctx, P, Q, kVal, hZoom, math.metric, zPass);
                    ctx.strokeStyle = motif.color;
                    ctx.stroke();
                });

                // Draw line directly in the Fixed Model FD
                if (state.modelFD && state.modelFD.length > 0 && zPass >= 0) {
                    ctx.beginPath();
                    const startModel = projector.project(motif.p1, kVal, hZoom, math.metric);
                    ctx.moveTo(startModel.u, startModel.v);
                    renderer.drawSegment(ctx, motif.p1, motif.p2, kVal, hZoom, math.metric, 0);
                    ctx.strokeStyle = 'rgba(255, 0, 0, 0.8)'; // Red to match the model FD
                    ctx.lineWidth = 3;
                    ctx.stroke();
                    ctx.lineWidth = 2; // Reset for next iteration
                }
            }
        });

        // 3. Draw Active Preview
        if (isDrawing && posA3d && posB3d) {
            const invHome = GeneratorFactory.inverse(state.homeMat);
            const homeA = GeometryMath.multMatVect(invHome, posA3d);
            const homeB = GeometryMath.multMatVect(invHome, posB3d);

            // Pull back to Model space using inverse of the closest Town FD
            const bestIdx = state.getClosestTownMatIndex(homeA, math.metric, GeneratorFactory);
            const invTown = GeneratorFactory.inverse(state.townMats[bestIdx]);

            const P_model = GeometryMath.multMatVect(invTown, homeA);
            const Q_model = GeometryMath.multMatVect(invTown, homeB);

            ctx.strokeStyle = 'rgba(0,0,0,0.5)';
            mats.forEach(M => {
                const viewMat = GeometryMath.multMatMat(state.homeMat, M);
                const P = GeometryMath.multMatVect(viewMat, P_model);
                const Q = GeometryMath.multMatVect(viewMat, Q_model);

                ctx.beginPath();
                const start = projector.project(P, kVal, hZoom, math.metric);
                ctx.moveTo(start.u, start.v);
                renderer.drawSegment(ctx, P, Q, kVal, hZoom, math.metric, zPass);
                ctx.stroke();
            });

            // Draw preview line directly in the Fixed Model FD
            if (state.modelFD && state.modelFD.length > 0 && zPass >= 0) {
                ctx.beginPath();
                const startModel = projector.project(P_model, kVal, hZoom, math.metric);
                ctx.moveTo(startModel.u, startModel.v);
                renderer.drawSegment(ctx, P_model, Q_model, kVal, hZoom, math.metric, 0);
                ctx.strokeStyle = 'rgba(255, 0, 0, 0.5)'; // Semi-transparent red
                ctx.lineWidth = 3;
                ctx.stroke();
            }
        }

        // Draw Frieze Translation Axis
        if (state.modelOrbifold && state.modelOrbifold.geometry === 'F' && zPass >= 0) {
            const P_left = GeometryMath.multMatVect(state.homeMat, [1, -10000, 0]);
            const P_right = GeometryMath.multMatVect(state.homeMat, [1, 10000, 0]);
            const start = projector.project(P_left, kVal, hZoom, math.metric);
            const end = projector.project(P_right, kVal, hZoom, math.metric);
            if (start && end) {
                ctx.beginPath();
                ctx.moveTo(start.u, start.v);
                ctx.lineTo(end.u, end.v);
                ctx.strokeStyle = 'rgba(0, 150, 255, 0.6)';
                ctx.lineWidth = 2;
                ctx.setLineDash([8, 8]);
                ctx.stroke();
                ctx.setLineDash([]);
            }
        }

        // 4. Draw Parameter Handles (Edit Mode)
        if (appMode === 'edit' && state.paramPts && zPass >= 0) {
            for (let j = 1; j < state.paramPts.length; j++) {
                if (!state.paramPts[j]) continue;
                const [P, Q, twist] = state.paramPts[j];
                
                const Pv = GeometryMath.multMatVect(state.homeMat, P);
                const Qv = GeometryMath.multMatVect(state.homeMat, Q);
                
                ctx.beginPath();
                const startP = projector.project(Pv, kVal, hZoom, math.metric);
                if (!startP) continue;
                ctx.moveTo(startP.u, startP.v);
                renderer.drawSegment(ctx, Pv, Qv, kVal, hZoom, math.metric, 0);
                ctx.strokeStyle = "rgba(0, 200, 0, 0.8)";
                ctx.lineWidth = 3;
                ctx.stroke();
                
                const sP = projector.project(Pv, kVal, hZoom, math.metric);
                const sQ = projector.project(Qv, kVal, hZoom, math.metric);
                
                const pIsOrigin = Math.abs(P[1]) < 1e-5 && Math.abs(P[2]) < 1e-5;
                const qIsOrigin = Math.abs(Q[1]) < 1e-5 && Math.abs(Q[2]) < 1e-5;
                
                if (sP && !pIsOrigin) {
                    ctx.beginPath(); ctx.arc(sP.u, sP.v, 5, 0, Math.PI * 2);
                    ctx.fillStyle = (state.editState.active && state.editState.paramNum === j && state.editState.paramEnd === 0) ? "yellow" : "green";
                    ctx.fill(); ctx.stroke();
                }
                if (sQ && !qIsOrigin) {
                    ctx.beginPath(); ctx.arc(sQ.u, sQ.v, 5, 0, Math.PI * 2);
                    ctx.fillStyle = (state.editState.active && state.editState.paramNum === j && state.editState.paramEnd === 1) ? "yellow" : "green";
                    ctx.fill(); ctx.stroke();
                }
                
                if (state.modelStructure.stepEdges[j] === 3 || state.modelStructure.stepEdges[j] === 8) {
                    const t = Math.max(0, Math.min(1, twist));
                    let twistPt = GeneratorFactory.vectPlus(GeneratorFactory.scalarVect(1 - t, P), GeneratorFactory.scalarVect(t, Q));
                    if (math.metric !== 0) {
                        const d = (math.metric * twistPt[0] * twistPt[0]) + twistPt[1] * twistPt[1] + twistPt[2] * twistPt[2];
                        let s = 1 / Math.sqrt(Math.abs(d));
                        if (math.metric === -1 && twistPt[0] < 0) s = -s;
                        twistPt = [twistPt[0] * s, twistPt[1] * s, twistPt[2] * s];
                    }
                    const sTwist = projector.project(GeometryMath.multMatVect(state.homeMat, twistPt), kVal, hZoom, math.metric);
                    if (sTwist) {
                        ctx.beginPath();
                        const r = 6;
                        ctx.moveTo(sTwist.u, sTwist.v - r);
                        ctx.lineTo(sTwist.u + r, sTwist.v);
                        ctx.lineTo(sTwist.u, sTwist.v + r);
                        ctx.lineTo(sTwist.u - r, sTwist.v);
                        ctx.closePath();
                        ctx.fillStyle = (state.editState.active && state.editState.paramNum === j && state.editState.paramEnd === -1) ? "yellow" : "orange";
                        ctx.fill(); ctx.stroke();
                    }
                }
            }
        }
    };

    if (math.metric === 1) {
        const backMats = [];
        const frontMats = [];
        if (state.modelFD && state.modelFD.length > 0) {
            mats.forEach(M => {
                const viewMat = GeometryMath.multMatMat(state.homeMat, M);
                let zSum = 0;
                state.modelFD.forEach(p => {
                    zSum += GeometryMath.multMatVect(viewMat, p)[0];
                });
                if (zSum < 0) backMats.push(M);
                else frontMats.push(M);
            });
        } else {
            frontMats.push(...mats);
        }

        // Back pass
        drawScene(backMats, -1);

        // Lightening layer for the back
        ctx.beginPath();
        ctx.arc(projector.cx, projector.cy, projector.r * hZoom, 0, Math.PI * 2);
        ctx.fillStyle = 'rgba(255, 255, 255, 0.75)';
        ctx.fill();

        // Front pass
        drawScene(frontMats, 1);
    } else {
        // Single pass for E and H
        drawScene(mats, 0);
    }
    
    // Draw an orange dot at the screen center
    ctx.beginPath();
    ctx.arc(projector.cx, projector.cy, 4, 0, Math.PI * 2);
    ctx.fillStyle = 'orange';
    ctx.fill();
    ctx.strokeStyle = 'black';
    ctx.lineWidth = 1;
    ctx.stroke();


}

function resize() {
    canvas.width = canvas.clientWidth;
    canvas.height = canvas.clientHeight;
    projector = new Projector(
        canvas.width / 2, 
        canvas.height / 2, 
        Math.min(canvas.width, canvas.height) * 0.4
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

// Mode Listeners
document.getElementById('mode-draw').onchange = () => { appMode = 'draw'; draw(); };
document.getElementById('mode-edit').onchange = () => { appMode = 'edit'; draw(); };
document.getElementById('mode-morph').onchange = (e) => { morphMode = e.target.checked; };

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
    
    if (appMode === 'edit') {
        const projectFn = (p) => projector.project(p, kVal, hZoom, math.metric);
        if (state.hitTestParams([e.offsetX, e.offsetY], projectFn, GeneratorFactory, math.metric, 8)) {
            draw(); // Re-render to show active handle in yellow
        }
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
                if (state.modelOrbifold && state.modelOrbifold.geometry === 'F') {
                    const invHome = GeneratorFactory.inverse(dragStartHomeMat);
                    const mA = GeometryMath.multMatVect(invHome, posA3d);
                    const mB = GeometryMath.multMatVect(invHome, cur3d);
                    const dx = mB[1] - mA[1]; // Constrain strictly to X-axis translation
                    const mTrans = [
                        [1, 0, 0],
                        [dx, 1, 0],
                        [0, 0, 1]
                    ];
                    state.homeMat = GeometryMath.multMatMat(dragStartHomeMat, mTrans);
                } else if (state.modelOrbifold && state.modelOrbifold.geometry === 'R') {
                    return; // Rosettes are rigidly locked to the center; block panning entirely
                } else {
                    const trans = GeneratorFactory.transMat(posA3d, cur3d, math.metric);
                    state.homeMat = GeometryMath.multMatMat(trans, dragStartHomeMat);
                } 
            
            // Slide Town/Update Home 
            const shiftMat = state.updateHome(math, GeneratorFactory);
            if (shiftMat) {
                dragStartHomeMat = state.homeMat;
                posA3d = cur3d; // Re-anchor the drag vector so we don't snap back
            }
            draw();
        }
        return;
    }
    
    if (appMode === 'edit' && state.editState.active) {
        const mouseScene = projector.unproject(e.offsetX, e.offsetY, kVal, math.metric, hZoom, e.shiftKey);
        if (!mouseScene) return;
        
        const invHome = GeneratorFactory.inverse(state.editState.dragStartHomeMat || state.homeMat);
        const mouseModel = GeometryMath.multMatVect(invHome, mouseScene);
        
        const dragResult = state.updateParamDrag(mouseModel, math.metric, GeneratorFactory);
        if (dragResult === true || (dragResult && dragResult.type === 'length')) {
            const genRes = GeneratorFactory.generate(state.modelOrbifold, state.modelStructure);
            shiftFriezeModel(genRes, state.modelOrbifold.geometry);

            state.modelFD = genRes.vertices || [];
            state.modelFDFill = genRes.modelFDFill || genRes.vertices || [];
            state.modelFDSegments = genRes.modelFDSegments || [];
            state.modelAtoms = genRes.atoms || [];
            state.yardMats = genRes.yardMats || [];
            state.townMats = genRes.townMats || [];
            state.paramPts = genRes.paramPts || [];
            state.modelStructure = genRes.structure;
            state.modelFDCent = genRes.modelFDCent || [1, 0, 0];
            
            if (dragResult.type === 'length') {
                const { paramNum, paramEnd, dragFixedScene, dragStartHomeMat } = state.editState;
                const F = dragResult.F;
                
                const paramDragFixed = GeometryMath.multMatVect(dragStartHomeMat, dragFixedScene);
                const F_view = GeometryMath.multMatVect(dragStartHomeMat, F);
                
                const P_new = state.paramPts[paramNum][paramEnd];
                const Q_new = state.paramPts[paramNum][1 - paramEnd];
                
                if (state.modelOrbifold.geometry === 'F' || state.modelOrbifold.geometry === 'R') {
                    const E_new = P_new;
                    const E_scene_unadj = GeometryMath.multMatVect(dragStartHomeMat, E_new);
                    
                    const angle1 = Math.atan2(E_scene_unadj[2], E_scene_unadj[1]);
                    const angle2 = Math.atan2(mouseScene[2], mouseScene[1]);
                    const dTheta = angle2 - angle1;
                    
                    const cosA = Math.cos(dTheta);
                    const sinA = Math.sin(dTheta);
                    const rotMat = [
                        [1, 0, 0],
                        [0, cosA, -sinA],
                        [0, sinA, cosA]
                    ];
                    state.homeMat = GeometryMath.multMatMat(rotMat, dragStartHomeMat);
                } else {
                    const M = dragStartHomeMat;
                    const det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                              - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                              + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
                              
                    if (det >= 0) {
                        state.homeMat = GeneratorFactory.isomSeg2Seg(P_new, Q_new, F_view, paramDragFixed, 0, math.metric);
                    } else {
                        state.homeMat = GeneratorFactory.isomSeg2SegFlip(P_new, Q_new, F_view, paramDragFixed, math.metric);
                    }
                }
            }
            draw();
        } else if (dragResult === "redraw") {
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

    if (appMode === 'edit') {
        state.editState.active = false;
        state.editState.paramNum = -1;
        draw();
        return;
    }

    if (!isDrawing || !posA3d || !posB3d) { isDrawing = false; return; }
    // Pull back from Scene Space to Model space using inverse of homeMat and closest Town FD
    const invHome = GeneratorFactory.inverse(state.homeMat);
    const homeA = GeometryMath.multMatVect(invHome, posA3d);
    const homeB = GeometryMath.multMatVect(invHome, posB3d);

    const bestIdx = state.getClosestTownMatIndex(homeA, math.metric, GeneratorFactory);
    const invTown = GeneratorFactory.inverse(state.townMats[bestIdx]);

    state.globalMotifs.push({
        type: 'line',
        p1: GeometryMath.multMatVect(invTown, homeA),
        p2: GeometryMath.multMatVect(invTown, homeB),
        color: '#000'
    });
    posA = [0, 0]; posB = [0, 0];
    isDrawing = false;
    draw();
};

window.addEventListener('resize', resize);
initGallery();
resize();