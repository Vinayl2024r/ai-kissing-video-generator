// Utilities
const $ = (sel) => document.querySelector(sel);
const $$ = (sel) => Array.from(document.querySelectorAll(sel));
const toNumber = (el) => Number(el.value || 0);

// ---------------- Tabs ----------------
(function setupTabs() {
  $$('.tab').forEach((btn) => {
    btn.addEventListener('click', () => {
      $$('.tab').forEach((b) => b.classList.remove('is-active'));
      btn.classList.add('is-active');
      const target = btn.getAttribute('data-target');
      $$('.panel').forEach((p) => p.classList.remove('is-active'));
      if (target) $(target).classList.add('is-active');
    });
  });

  $$('.subtab').forEach((btn) => {
    btn.addEventListener('click', () => {
      const container = btn.closest('#sip');
      container.querySelectorAll('.subtab').forEach((b) => b.classList.remove('is-active'));
      btn.classList.add('is-active');
      const target = btn.getAttribute('data-target');
      container.querySelectorAll('.subpanel').forEach((p) => p.classList.remove('is-active'));
      if (target) container.querySelector(target).classList.add('is-active');
    });
  });
})();

// ---------------- 4D Vector Math ----------------
function readVector(prefix) {
  return [
    toNumber($(`#${prefix}-w`)),
    toNumber($(`#${prefix}-x`)),
    toNumber($(`#${prefix}-y`)),
    toNumber($(`#${prefix}-z`)),
  ];
}

function vecAdd(a, b) { return a.map((v, i) => v + b[i]); }
function vecSub(a, b) { return a.map((v, i) => v - b[i]); }
function vecDot(a, b) { return a.reduce((s, v, i) => s + v * b[i], 0); }
function vecNorm(a) { return Math.sqrt(vecDot(a, a)); }
function vecDistance(a, b) { return vecNorm(vecSub(a, b)); }
function vecAngle(a, b) {
  const d = vecDot(a, b);
  const denom = vecNorm(a) * vecNorm(b);
  if (denom === 0) return NaN;
  const c = Math.min(1, Math.max(-1, d / denom));
  return Math.acos(c);
}

(function setupVectorUI() {
  const out = $('#vec-results');
  $('#btn-vec-add').addEventListener('click', () => {
    const a = readVector('vecA');
    const b = readVector('vecB');
    out.textContent = `A + B = [${vecAdd(a, b).map(n => n.toFixed(6)).join(', ')}]`;
  });
  $('#btn-vec-sub').addEventListener('click', () => {
    const a = readVector('vecA');
    const b = readVector('vecB');
    out.textContent = `A - B = [${vecSub(a, b).map(n => n.toFixed(6)).join(', ')}]`;
  });
  $('#btn-vec-dot').addEventListener('click', () => {
    const a = readVector('vecA');
    const b = readVector('vecB');
    out.textContent = `Dot(A, B) = ${vecDot(a, b).toFixed(6)}`;
  });
  $('#btn-vec-norms').addEventListener('click', () => {
    const a = readVector('vecA');
    const b = readVector('vecB');
    out.textContent = `‖A‖ = ${vecNorm(a).toFixed(6)}\n‖B‖ = ${vecNorm(b).toFixed(6)}`;
  });
  $('#btn-vec-distance').addEventListener('click', () => {
    const a = readVector('vecA');
    const b = readVector('vecB');
    out.textContent = `Distance(A, B) = ${vecDistance(a, b).toFixed(6)}`;
  });
  $('#btn-vec-angle').addEventListener('click', () => {
    const a = readVector('vecA');
    const b = readVector('vecB');
    const ang = vecAngle(a, b);
    out.textContent = Number.isNaN(ang) ? 'Angle undefined for zero vector' : `Angle(A, B) = ${ang.toFixed(6)} rad`;
  });
  $('#btn-vec-clear').addEventListener('click', () => { out.textContent = ''; $$('[id^="vecA-"], [id^="vecB-"]').forEach(i => i.value = ''); });
})();

// ---------------- 4x4 Matrix Math ----------------
function createMatrixInputs(rootId) {
  const root = document.getElementById(rootId);
  root.innerHTML = '';
  for (let r = 0; r < 4; r += 1) {
    for (let c = 0; c < 4; c += 1) {
      const input = document.createElement('input');
      input.type = 'number';
      input.step = 'any';
      input.placeholder = `${r},${c}`;
      input.id = `${rootId}-${r}-${c}`;
      root.appendChild(input);
    }
  }
}
createMatrixInputs('matrix-M');
createMatrixInputs('matrix-N');

function readMatrix(prefix) {
  const m = new Array(4).fill(0).map(() => new Array(4).fill(0));
  for (let r = 0; r < 4; r += 1) {
    for (let c = 0; c < 4; c += 1) {
      m[r][c] = toNumber(document.getElementById(`${prefix}-${r}-${c}`));
    }
  }
  return m;
}

function matMul(a, b) {
  const out = new Array(4).fill(0).map(() => new Array(4).fill(0));
  for (let r = 0; r < 4; r += 1) {
    for (let c = 0; c < 4; c += 1) {
      let sum = 0;
      for (let k = 0; k < 4; k += 1) sum += a[r][k] * b[k][c];
      out[r][c] = sum;
    }
  }
  return out;
}

function matTranspose(a) {
  const out = new Array(4).fill(0).map(() => new Array(4).fill(0));
  for (let r = 0; r < 4; r += 1) {
    for (let c = 0; c < 4; c += 1) {
      out[c][r] = a[r][c];
    }
  }
  return out;
}

function matDet(m) {
  // Determinant via Gaussian elimination with partial pivoting
  const a = m.map(row => row.slice());
  let det = 1;
  for (let i = 0; i < 4; i += 1) {
    // pivot
    let pivotRow = i;
    for (let r = i + 1; r < 4; r += 1) {
      if (Math.abs(a[r][i]) > Math.abs(a[pivotRow][i])) pivotRow = r;
    }
    if (Math.abs(a[pivotRow][i]) < 1e-15) return 0;
    if (pivotRow !== i) {
      [a[i], a[pivotRow]] = [a[pivotRow], a[i]];
      det *= -1;
    }
    det *= a[i][i];
    const piv = a[i][i];
    for (let r = i + 1; r < 4; r += 1) {
      const f = a[r][i] / piv;
      for (let c = i; c < 4; c += 1) a[r][c] -= f * a[i][c];
    }
  }
  return det;
}

function matInverse(m) {
  const a = m.map((row, r) => row.slice());
  const inv = new Array(4).fill(0).map((_, r) => new Array(4).fill(0).map((__, c) => (r === c ? 1 : 0)));
  for (let i = 0; i < 4; i += 1) {
    // pivot
    let pivotRow = i;
    for (let r = i + 1; r < 4; r += 1) if (Math.abs(a[r][i]) > Math.abs(a[pivotRow][i])) pivotRow = r;
    if (Math.abs(a[pivotRow][i]) < 1e-15) return null;
    if (pivotRow !== i) {
      [a[i], a[pivotRow]] = [a[pivotRow], a[i]];
      [inv[i], inv[pivotRow]] = [inv[pivotRow], inv[i]];
    }
    const piv = a[i][i];
    for (let c = 0; c < 4; c += 1) { a[i][c] /= piv; inv[i][c] /= piv; }
    for (let r = 0; r < 4; r += 1) {
      if (r === i) continue;
      const f = a[r][i];
      for (let c = 0; c < 4; c += 1) {
        a[r][c] -= f * a[i][c];
        inv[r][c] -= f * inv[i][c];
      }
    }
  }
  return inv;
}

function matVecMul(m, v) {
  const out = new Array(4).fill(0);
  for (let r = 0; r < 4; r += 1) {
    out[r] = m[r][0]*v[0] + m[r][1]*v[1] + m[r][2]*v[2] + m[r][3]*v[3];
  }
  return out;
}

function fmtMatrix(m) {
  return m.map(row => `[${row.map(n => n.toFixed(6)).join(', ')}]`).join('\n');
}

(function setupMatrixUI() {
  const out = $('#mat-results');
  $('#btn-mat-mul').addEventListener('click', () => {
    const M = readMatrix('matrix-M');
    const N = readMatrix('matrix-N');
    out.textContent = `M × N =\n${fmtMatrix(matMul(M, N))}`;
  });
  $('#btn-mat-transpose').addEventListener('click', () => {
    const M = readMatrix('matrix-M');
    out.textContent = `Transpose(M) =\n${fmtMatrix(matTranspose(M))}`;
  });
  $('#btn-mat-det').addEventListener('click', () => {
    const M = readMatrix('matrix-M');
    out.textContent = `det(M) = ${matDet(M).toFixed(6)}`;
  });
  $('#btn-mat-inv').addEventListener('click', () => {
    const M = readMatrix('matrix-M');
    const inv = matInverse(M);
    out.textContent = inv ? `M⁻¹ =\n${fmtMatrix(inv)}` : 'Matrix is singular (no inverse)';
  });
  $('#btn-mat-mv').addEventListener('click', () => {
    const M = readMatrix('matrix-M');
    const v = [toNumber($('#mat-v-w')), toNumber($('#mat-v-x')), toNumber($('#mat-v-y')), toNumber($('#mat-v-z'))];
    out.textContent = `M × v = [${matVecMul(M, v).map(n => n.toFixed(6)).join(', ')}]`;
  });
  $('#btn-mat-clear').addEventListener('click', () => { out.textContent = ''; $$('#matrices input').forEach(i => i.value = ''); });
})();

// ---------------- Quaternion Math ----------------
function readQuat(prefix) {
  return [
    toNumber($(`#${prefix}-w`)),
    toNumber($(`#${prefix}-x`)),
    toNumber($(`#${prefix}-y`)),
    toNumber($(`#${prefix}-z`)),
  ];
}

function qMul(a, b) {
  const [aw, ax, ay, az] = a;
  const [bw, bx, by, bz] = b;
  return [
    aw*bw - ax*bx - ay*by - az*bz,
    aw*bx + ax*bw + ay*bz - az*by,
    aw*by - ax*bz + ay*bw + az*bx,
    aw*bz + ax*by - ay*bx + az*bw,
  ];
}

function qConj(q) { return [q[0], -q[1], -q[2], -q[3]]; }
function qNorm(q) { return Math.sqrt(q[0]*q[0] + q[1]*q[1] + q[2]*q[2] + q[3]*q[3]); }
function qNormalize(q) {
  const n = qNorm(q);
  if (n === 0) return [0,0,0,0];
  return q.map(v => v / n);
}
function qInv(q) {
  const conj = qConj(q);
  const n2 = qNorm(q) ** 2;
  if (n2 === 0) return null;
  return conj.map(v => v / n2);
}

(function setupQuatUI() {
  const out = $('#q-results');
  $('#btn-q-mul').addEventListener('click', () => {
    const q1 = readQuat('q1');
    const q2 = readQuat('q2');
    out.textContent = `q1 × q2 = [${qMul(q1, q2).map(n => n.toFixed(6)).join(', ')}]`;
  });
  $('#btn-q-conj').addEventListener('click', () => {
    const q1 = readQuat('q1');
    out.textContent = `conj(q1) = [${qConj(q1).map(n => n.toFixed(6)).join(', ')}]`;
  });
  $('#btn-q-norm').addEventListener('click', () => {
    const q1 = readQuat('q1');
    out.textContent = `‖q1‖ = ${qNorm(q1).toFixed(6)}`;
  });
  $('#btn-q-normalize').addEventListener('click', () => {
    const q1 = readQuat('q1');
    out.textContent = `normalize(q1) = [${qNormalize(q1).map(n => n.toFixed(6)).join(', ')}]`;
  });
  $('#btn-q-inv').addEventListener('click', () => {
    const q1 = readQuat('q1');
    const inv = qInv(q1);
    out.textContent = inv ? `q1⁻¹ = [${inv.map(n => n.toFixed(6)).join(', ')}]` : 'Quaternion not invertible (norm 0)';
  });
  $('#btn-q-clear').addEventListener('click', () => { out.textContent = ''; $$('#quaternions input').forEach(i => i.value = ''); });
})();

// ---------------- SIP Calculators ----------------
function formatCurrency(n) {
  const abs = Math.abs(n);
  if (abs >= 1e7) return `₹${(n/1e7).toFixed(2)} Cr`;
  if (abs >= 1e5) return `₹${(n/1e5).toFixed(2)} L`;
  return `₹${n.toLocaleString('en-IN', { maximumFractionDigits: 0 })}`;
}

function compoundMonthly(ratePa) {
  return ratePa / 100 / 12;
}

function calcRegularSIP(monthly, ratePa, years) {
  const r = compoundMonthly(ratePa);
  const n = years * 12;
  let value = 0;
  for (let i = 0; i < n; i += 1) value = (value + monthly) * (1 + r);
  const invested = monthly * n;
  const gain = value - invested;
  return { value, invested, gain };
}

function seriesRegularSIP(monthly, ratePa, years) {
  const r = compoundMonthly(ratePa);
  const n = years * 12;
  let value = 0;
  const points = [];
  for (let i = 0; i < n; i += 1) {
    value = (value + monthly) * (1 + r);
    points.push(value);
  }
  return points;
}

function calcStepupSIP(startMonthly, stepupPercent, ratePa, years) {
  const r = compoundMonthly(ratePa);
  const n = years * 12;
  const step = stepupPercent / 100;
  let value = 0;
  let invested = 0;
  for (let i = 0; i < n; i += 1) {
    const yearIndex = Math.floor(i / 12);
    const m = startMonthly * Math.pow(1 + step, yearIndex);
    invested += m;
    value = (value + m) * (1 + r);
  }
  return { value, invested, gain: value - invested };
}

function seriesStepupSIP(startMonthly, stepupPercent, ratePa, years) {
  const r = compoundMonthly(ratePa);
  const n = years * 12;
  const step = stepupPercent / 100;
  let value = 0;
  const points = [];
  for (let i = 0; i < n; i += 1) {
    const yearIndex = Math.floor(i / 12);
    const m = startMonthly * Math.pow(1 + step, yearIndex);
    value = (value + m) * (1 + r);
    points.push(value);
  }
  return points;
}

function calcLumpsum(principal, ratePa, years) {
  const r = ratePa / 100;
  const value = principal * Math.pow(1 + r, years);
  return { value, invested: principal, gain: value - principal };
}

function seriesLumpsum(principal, ratePa, years) {
  const r = ratePa / 100;
  const points = [];
  for (let i = 1; i <= years; i += 1) points.push(principal * Math.pow(1 + r, i));
  return points;
}

let sipChart, stepChart, lumpChart;

function renderChart(ctx, series, label) {
  if (!ctx) return null;
  const labels = series.map((_, i) => `${i+1}`);
  return new Chart(ctx, {
    type: 'line',
    data: {
      labels,
      datasets: [{
        label,
        data: series,
        borderColor: 'rgba(110, 231, 183, 1)',
        backgroundColor: 'rgba(110, 231, 183, 0.1)',
        tension: 0.15,
        pointRadius: 0,
      }]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      scales: {
        x: { ticks: { color: '#94a3b8' }, grid: { color: 'rgba(148,163,184,0.1)' } },
        y: { ticks: { color: '#94a3b8', callback: (v) => formatCurrency(v) }, grid: { color: 'rgba(148,163,184,0.1)' } }
      },
      plugins: {
        legend: { labels: { color: '#e2e8f0' } },
        tooltip: { callbacks: { label: (ctx) => `${ctx.dataset.label}: ${formatCurrency(ctx.parsed.y)}` } }
      }
    }
  });
}

(function setupSIPUI() {
  // Regular
  $('#btn-sip-calc').addEventListener('click', () => {
    const monthly = toNumber($('#sip-monthly'));
    const rate = toNumber($('#sip-rate'));
    const years = toNumber($('#sip-years'));
    const res = calcRegularSIP(monthly, rate, years);
    $('#sip-summary').innerHTML = `
      <div><strong>Invested:</strong> ${formatCurrency(res.invested)}</div>
      <div><strong>Est. Gain:</strong> ${formatCurrency(res.gain)}</div>
      <div><strong>Maturity:</strong> ${formatCurrency(res.value)}</div>
    `;
    const series = seriesRegularSIP(monthly, rate, years);
    if (sipChart) sipChart.destroy();
    sipChart = renderChart($('#sip-chart'), series, 'Portfolio Value (monthly)');
  });
  $('#btn-sip-clear').addEventListener('click', () => {
    $('#sip-summary').textContent = '';
    if (sipChart) sipChart.destroy();
    $$('#sip-regular input').forEach(i => i.value = '');
  });

  // Step-up
  $('#btn-stepup-calc').addEventListener('click', () => {
    const monthly = toNumber($('#stepup-monthly'));
    const stepup = toNumber($('#stepup-percent'));
    const rate = toNumber($('#stepup-rate'));
    const years = toNumber($('#stepup-years'));
    const res = calcStepupSIP(monthly, stepup, rate, years);
    $('#stepup-summary').innerHTML = `
      <div><strong>Invested:</strong> ${formatCurrency(res.invested)}</div>
      <div><strong>Est. Gain:</strong> ${formatCurrency(res.gain)}</div>
      <div><strong>Maturity:</strong> ${formatCurrency(res.value)}</div>
    `;
    const series = seriesStepupSIP(monthly, stepup, rate, years);
    if (stepChart) stepChart.destroy();
    stepChart = renderChart($('#stepup-chart'), series, 'Portfolio Value (monthly)');
  });
  $('#btn-stepup-clear').addEventListener('click', () => {
    $('#stepup-summary').textContent = '';
    if (stepChart) stepChart.destroy();
    $$('#sip-stepup input').forEach(i => i.value = '');
  });

  // Lumpsum
  $('#btn-lump-calc').addEventListener('click', () => {
    const principal = toNumber($('#lump-principal'));
    const rate = toNumber($('#lump-rate'));
    const years = toNumber($('#lump-years'));
    const res = calcLumpsum(principal, rate, years);
    $('#lump-summary').innerHTML = `
      <div><strong>Invested:</strong> ${formatCurrency(res.invested)}</div>
      <div><strong>Est. Gain:</strong> ${formatCurrency(res.gain)}</div>
      <div><strong>Maturity:</strong> ${formatCurrency(res.value)}</div>
    `;
    const series = seriesLumpsum(principal, rate, years);
    if (lumpChart) lumpChart.destroy();
    lumpChart = renderChart($('#lump-chart'), series, 'Portfolio Value (yearly)');
  });
  $('#btn-lump-clear').addEventListener('click', () => {
    $('#lump-summary').textContent = '';
    if (lumpChart) lumpChart.destroy();
    $$('#sip-lumpsum input').forEach(i => i.value = '');
  });
})();