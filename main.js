import { OrbifoldParser } from './core/OrbifoldParser.js';
import { Projector } from './core/Projector.js';
import { StateManager } from './core/StateManager.js';
import { INF } from './math/Constants.js';

const parser = new OrbifoldParser();
const state = new StateManager();
const canvas = document.getElementById('mainCanvas');
const ctx = canvas.getContext('2d');

let projector;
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
    if (!projector) return;
    ctx.clearRect(0, 0, canvas.width, canvas.height);

    // Draw the boundary of the geometry (Poincare Disk / Sphere limit)
    ctx.beginPath();
    ctx.arc(projector.cx, projector.cy, projector.r, 0, Math.PI * 2);
    ctx.strokeStyle = '#ccc';
    ctx.setLineDash([5, 5]);
    ctx.stroke();
    ctx.setLineDash([]);
}

function resize() {
    canvas.width = canvas.clientWidth;
    canvas.height = canvas.clientHeight;
    projector = new Projector(canvas.width / 2, canvas.height / 2, Math.min(canvas.width, canvas.height) * 0.4);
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

window.addEventListener('resize', resize);
initGallery();
resize();