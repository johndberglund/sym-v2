import { OrbifoldParser } from './core/OrbifoldParser.js';
import { Projector } from './core/Projector.js';

const parser = new OrbifoldParser();
const canvas = document.getElementById('mainCanvas');
const ctx = canvas.getContext('2d');

let projector;
const statusEl = document.getElementById('geom-type');
const stringEl = document.getElementById('orb-string');
const errorEl = document.getElementById('error-log');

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

    // Update UI
    const gMap = { 'H': 'Hyperbolic', 'E': 'Euclidean', 'S': 'Spherical' };
    const rosetteLabel = res.isRosette ? " Rosette" : "";
    statusEl.textContent = `${gMap[res.geometry]}${rosetteLabel} (χ = ${res.chi.toFixed(4)})`;
    stringEl.textContent = res.string;
    errorEl.textContent = res.isValid ? "" : res.error;

    draw();
}

function parseNumList(str) {
    return str.split(',').map(s => s.trim() === '∞' ? parser.INF : parseInt(s)).filter(n => !isNaN(n));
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

window.addEventListener('resize', resize);
resize();