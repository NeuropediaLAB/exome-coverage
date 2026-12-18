'use strict';

let D = null, G = null;
const $ = (s) => document.querySelector(s);
const $$ = (s) => Array.from(document.querySelectorAll(s));

const VENDOR_COLORS = {
  'Agilent': '#e0783a',
  'Roche': '#3d8bfd',
  'IDT': '#b07cf5',
  'Twist Biosciences': '#1fc8a9',
  'Twist': '#1fc8a9',
  'Illumina': '#f2b632',
  'MGI': '#9aa7b4',
  'MedGenome': '#f06292',
  'AstraZeneca': '#5c7cfa',
};
const colorFor = (v) => VENDOR_COLORS[v] || '#c9d1d9';

const shortId = (id) => id.replace(/^Exome-/, '').replace(/_/g, ' ');
const esc = (s) => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
const pct = (v) => (v * 100).toFixed(1) + ' %';

const tip = $('#tooltip');
function showTip(html, ev) {
  tip.innerHTML = html;
  tip.style.display = 'block';
  const pad = 14;
  let x = ev.clientX + pad, y = ev.clientY + pad;
  const r = tip.getBoundingClientRect();
  if (x + r.width > innerWidth - 8) x = ev.clientX - r.width - pad;
  if (y + r.height > innerHeight - 8) y = ev.clientY - r.height - pad;
  tip.style.left = x + 'px';
  tip.style.top = y + 'px';
}
function hideTip() { tip.style.display = 'none'; }
function bindTips(root) {
  root.querySelectorAll('[data-tip]').forEach((el) => {
    el.addEventListener('mousemove', (ev) => { showTip(el.getAttribute('data-tip'), ev); });
    el.addEventListener('mouseleave', hideTip);
  });
}

function svg(w, h, inner) {
  return `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-width:${w}px;display:block" xmlns="http://www.w3.org/2000/svg">${inner}</svg>`;
}
function axisText(x, y, t, opts = {}) {
  return `<text x="${x}" y="${y}" fill="${opts.fill || '#8ea0b3'}" font-size="${opts.size || 11}" text-anchor="${opts.anchor || 'middle'}" ${opts.weight ? `font-weight="${opts.weight}"` : ''}>${esc(t)}</text>`;
}

// ------------------------------------------------------------------ tabs
function initTabs() {
  $$('#tabs button').forEach((b) => {
    b.addEventListener('click', () => {
      $$('#tabs button').forEach((x) => x.classList.remove('active'));
      $$('section.tab').forEach((x) => x.classList.remove('active'));
      b.classList.add('active');
      $('#tab-' + b.dataset.tab).classList.add('active');
      if (b.dataset.tab === 'rendimiento') renderEmpirical();
      if (b.dataset.tab === 'cromosomas') renderHeat();
      if (b.dataset.tab === 'gen') { ensureGeneList(); renderGene(); renderMissing(); }
    });
  });
}

// ------------------------------------------------------------------ panoramica
let selectedKit = null;

function renderPanorama() {
  const onlyWhole = $('#onlywhole').checked;
  const kits = D.kits.filter((k) => (onlyWhole ? k.is_whole_exome : true));

  $('#kpi-kits').textContent = D.kits.length;
  $('#kpi-cds').textContent = (D.cds_total_bp / 1e6).toFixed(1).replace('.', ',') + ' Mb';
  $('#kpi-core').textContent = D.core_cds_pct.toFixed(1).replace('.', ',') + ' %';
  $('#kpi-emp').textContent = D.empirical.length;

  // leyenda de fabricantes
  const vendors = [...new Set(D.kits.map((k) => k.vendor))];
  $('#legend-vendors').innerHTML = vendors
    .map((v) => `<span><i style="background:${colorFor(v)}"></i>${esc(v)}</span>`).join('');

  // scatter
  const W = 980, H = 430, L = 58, R = 20, T = 18, B = 46;
  const xs = kits.map((k) => Math.log10(k.target_mb));
  const xmin = Math.min(...xs) - 0.12, xmax = Math.max(...xs) + 0.12;
  const ymin = onlyWhole ? 78 : 0, ymax = 100.5;
  const sx = (v) => L + ((Math.log10(v) - xmin) / (xmax - xmin)) * (W - L - R);
  const sy = (v) => H - B - ((v - ymin) / (ymax - ymin)) * (H - T - B);

  let g = '';
  // grid Y
  const yticks = onlyWhole ? [80, 85, 90, 95, 100] : [0, 20, 40, 60, 80, 100];
  for (const t of yticks) {
    g += `<line x1="${L}" x2="${W - R}" y1="${sy(t)}" y2="${sy(t)}" stroke="#22303f" stroke-width="1"/>`;
    g += axisText(L - 8, sy(t) + 4, t + ' %', { anchor: 'end' });
  }
  // grid X (log)
  for (const t of [10, 20, 40, 60, 80, 100, 150, 200]) {
    const v = Math.log10(t);
    if (v < xmin || v > xmax) continue;
    g += `<line x1="${sx(t)}" x2="${sx(t)}" y1="${T}" y2="${H - B}" stroke="#1d2835" stroke-width="1"/>`;
    g += axisText(sx(t), H - B + 18, t);
  }
  g += axisText((L + W - R) / 2, H - 8, 'Tamaño de la región diana (Mb, escala log)', { fill: '#c9d1d9' });
  g = `<text x="16" y="${(T + H - B) / 2}" fill="#c9d1d9" font-size="11" text-anchor="middle" transform="rotate(-90 16 ${(T + H - B) / 2})">CDS canónico incluido en la diana (%)</text>` + g;
  // ejes
  g += `<line x1="${L}" x2="${W - R}" y1="${H - B}" y2="${H - B}" stroke="#3a4858"/>`;
  g += `<line x1="${L}" x2="${L}" y1="${T}" y2="${H - B}" stroke="#3a4858"/>`;

  // puntos
  const sorted = [...kits].sort((a, b) => b.design_ccds_pct - a.design_ccds_pct);
  for (const k of sorted) {
    const x = sx(k.target_mb), y = sy(k.design_ccds_pct);
    const c = colorFor(k.vendor);
    const tipHtml = `<b>${esc(k.kit)}</b><br>${esc(k.vendor)} · ${esc(k.family)}<br>
      Diana: ${k.target_mb.toFixed(2)} Mb (${k.n_intervals_merged.toLocaleString('es')} intervalos)<br>
      CDS canónico cubierto: <b>${k.design_ccds_pct.toFixed(2)} %</b><br>
      CDS ±25 pb: ${k.design_ccds25_pct.toFixed(2)} % · ±100 pb: ${k.design_ccds100_pct.toFixed(2)} %<br>
      Genes 100 %: ${k.genes_complete} · parciales: ${k.genes_partial} · 0 %: ${k.genes_zero}`;
    g += `<circle cx="${x}" cy="${y}" r="${selectedKit === k.id ? 9 : 6.5}" fill="${c}" fill-opacity="0.88" stroke="${selectedKit === k.id ? '#fff' : '#0f1419'}" stroke-width="${selectedKit === k.id ? 2 : 1}" data-tip="${esc(tipHtml)}" data-kit="${k.id}" style="cursor:pointer"/>`;
    g += axisText(x + 9, y + 4, shortId(k.id), { anchor: 'start', size: 10, fill: '#9fb0c2' });
  }
  const box = $('#chart-scatter');
  box.innerHTML = svg(W, H, g);
  bindTips(box);
  box.querySelectorAll('circle[data-kit]').forEach((c) => {
    c.addEventListener('click', () => {
      selectedKit = selectedKit === c.dataset.kit ? null : c.dataset.kit;
      renderTableDesigns();
      renderPanorama();
    });
  });

  $('#pan-warn').textContent = onlyWhole ? '' : 'Se incluye el panel OneSeq (CNV + exoma), diana muy reducida.';
  renderTableDesigns();
}

const DESIGN_COLS = [
  ['kit', 'Kit', (k) => k.kit],
  ['vendor', 'Fabricante', (k) => k.vendor],
  ['target_mb', 'Diana (Mb)', (k) => k.target_mb],
  ['design_ccds_pct', 'CDS %', (k) => k.design_ccds_pct],
  ['design_ccds25_pct', 'CDS ±25 %', (k) => k.design_ccds25_pct],
  ['design_ccds100_pct', 'CDS ±100 %', (k) => k.design_ccds100_pct],
  ['genes_complete', 'Genes 100 %', (k) => k.genes_complete],
  ['genes_zero', 'Genes 0 %', (k) => k.genes_zero],
  ['nar', 'CCDS diseño (NAR)', (k) => (k.narPct === undefined ? -1 : k.narPct)],
];
let designSort = { key: 'design_ccds_pct', dir: -1 };

function renderTableDesigns() {
  const onlyWhole = $('#onlywhole').checked;
  let rows = D.kits.filter((k) => (onlyWhole ? k.is_whole_exome : true));
  const empByKit = Object.fromEntries(D.empirical.map((e) => [e.kit, e]));
  rows.forEach((k) => {
    const e = (k.empirical && empByKit[k.empirical[0]]) || null;
    k.narPct = e ? (e.design_ccds_pct !== undefined ? e.design_ccds_pct * 100 : undefined) : undefined;
  });
  const col = DESIGN_COLS.find((c) => c[0] === designSort.key) || DESIGN_COLS[3];
  rows.sort((a, b) => {
    const va = col[2](a), vb = col[2](b);
    return (typeof va === 'string' ? va.localeCompare(vb) : va - vb) * designSort.dir;
  });
  const th = DESIGN_COLS.map((c) =>
    `<th data-key="${c[0]}">${c[1]}${designSort.key === c[0] ? (designSort.dir < 0 ? ' ▾' : ' ▴') : ''}</th>`).join('');
  const body = rows.map((k) => `<tr${selectedKit === k.id ? ' style="outline:2px solid '+colorFor(k.vendor)+';outline-offset:-2px"' : ''}>
    <td class="kitname"><span class="swatch" style="background:${colorFor(k.vendor)}"></span>${esc(k.kit)}</td>
    <td>${esc(k.vendor)}</td>
    <td>${k.target_mb.toFixed(2)}</td>
    <td><b>${k.design_ccds_pct.toFixed(2)}</b></td>
    <td>${k.design_ccds25_pct.toFixed(2)}</td>
    <td>${k.design_ccds100_pct.toFixed(2)}</td>
    <td>${k.genes_complete}</td>
    <td>${k.genes_zero}</td>
    <td>${k.narPct === undefined ? '–' : k.narPct.toFixed(1)}</td></tr>`).join('');
  const tbl = $('#tbl-designs');
  tbl.innerHTML = `<thead><tr>${th}</tr></thead><tbody>${body}</tbody>`;
  tbl.querySelectorAll('th').forEach((h) => {
    h.addEventListener('click', () => {
      const key = h.dataset.key;
      if (designSort.key === key) designSort.dir *= -1; else designSort = { key, dir: key === 'kit' || key === 'vendor' ? 1 : -1 };
      renderTableDesigns();
    });
  });
}

// ------------------------------------------------------------------ rendimiento
function renderEmpirical() {
  if (!D) return;
  const depth = $('#emp-depth').value;
  const region = $('#emp-region').value;
  const key = `cov${depth}_${region}`;
  const label = `Captura a ${depth}× · ${$('#emp-region').selectedOptions[0].text}`;

  const W = 980, LH = 300;
  const rows = [...D.empirical].sort((a, b) => b[key] - a[key]);
  const maxV = 1;
  const barH = 26, gap = 10, top = 26, left = 300, right = 70;
  const H = top + rows.length * (barH + gap) + 10;
  let g = '';
  for (const t of [0, 0.2, 0.4, 0.6, 0.8, 1]) {
    const x = left + (t / maxV) * (W - left - right);
    g += `<line x1="${x}" x2="${x}" y1="${top - 6}" y2="${H - 10}" stroke="#22303f"/>`;
    g += axisText(x, top - 12, Math.round(t * 100) + ' %');
  }
  rows.forEach((r, i) => {
    const y = top + i * (barH + gap);
    const w = (r[key] / maxV) * (W - left - right);
    const c = colorFor(r.manufacturer);
    const tp = `<b>${esc(r.kit)}</b><br>${esc(r.manufacturer)} · diana ${r.target_mb} Mb<br>
      ${label}: <b>${pct(r[key])}</b><br>Profundidad media: ${r.depth.toFixed(2)}× · Fold-80: ${r.fold80_target.toFixed(2)}<br>
      Captura 20× CCDS: ${pct(r.cov20_ccds)} · CCDS±25: ${pct(r.cov20_ccds25)}`;
    g += axisText(left - 10, y + barH / 2 + 4, r.kit, { anchor: 'end', size: 11.5, fill: '#dbe4ee' });
    g += `<rect x="${left}" y="${y}" width="${Math.max(w, 1)}" height="${barH}" rx="3" fill="${c}" fill-opacity="0.9" data-tip="${esc(tp)}"/>`;
    g += axisText(left + w + 6, y + barH / 2 + 4, pct(r[key]), { anchor: 'start', size: 11, fill: '#c9d1d9' });
  });
  const box = $('#chart-empbars');
  box.innerHTML = svg(W, H, g);
  bindTips(box);

  // scatter profundidad vs fold80
  {
    const w2 = 560, h2 = 340, L2 = 54, R2 = 18, T2 = 16, B2 = 44;
    const xs = D.empirical.map((e) => e.depth), ys = D.empirical.map((e) => e.fold80_target);
    const x0 = Math.min(...xs) - 2, x1 = Math.max(...xs) + 2, y0 = Math.min(...ys) - 0.2, y1 = Math.max(...ys) + 0.2;
    const px = (v) => L2 + ((v - x0) / (x1 - x0)) * (w2 - L2 - R2);
    const py = (v) => h2 - B2 - ((v - y0) / (y1 - y0)) * (h2 - T2 - B2);
    let s = '';
    for (let t = Math.ceil(x0 / 5) * 5; t <= x1; t += 5) {
      s += `<line x1="${px(t)}" x2="${px(t)}" y1="${T2}" y2="${h2 - B2}" stroke="#1d2835"/>` + axisText(px(t), h2 - B2 + 18, t);
    }
    for (let t = Math.ceil(y0 * 2) / 2; t <= y1; t += 0.5) {
      s += `<line x1="${L2}" x2="${w2 - R2}" y1="${py(t)}" y2="${py(t)}" stroke="#1d2835"/>` + axisText(L2 - 8, py(t) + 4, t.toFixed(1), { anchor: 'end' });
    }
    s += `<line x1="${L2}" x2="${w2 - R2}" y1="${h2 - B2}" y2="${h2 - B2}" stroke="#3a4858"/><line x1="${L2}" x2="${L2}" y1="${T2}" y2="${h2 - B2}" stroke="#3a4858"/>`;
    s += axisText((L2 + w2 - R2) / 2, h2 - 8, 'Profundidad media sobre la diana (×)', { fill: '#c9d1d9' });
    s += `<text x="14" y="${(T2 + h2 - B2) / 2}" fill="#c9d1d9" font-size="11" text-anchor="middle" transform="rotate(-90 14 ${(T2 + h2 - B2) / 2})">Fold-80 base penalty (menor = mejor)</text>`;
    for (const e of D.empirical) {
      const r = 4 + Math.sqrt(e.target_mb) * 0.9;
      const tp = `<b>${esc(e.kit)}</b><br>${esc(e.manufacturer)}<br>Profundidad: ${e.depth.toFixed(2)}× · Fold-80: ${e.fold80_target.toFixed(2)}<br>Diana: ${e.target_mb} Mb`;
      s += `<circle cx="${px(e.depth)}" cy="${py(e.fold80_target)}" r="${r}" fill="${colorFor(e.manufacturer)}" fill-opacity="0.82" stroke="#0f1419" data-tip="${esc(tp)}"/>`;
      s += axisText(px(e.depth) + r + 3, py(e.fold80_target) + 3, e.kit.replace('SureSelect Human All Exon ', 'SS ').replace('Hybridisation Panel ', '').replace('Enrichment', '').replace('Twist Biosciences', 'Twist'), { anchor: 'start', size: 9.5, fill: '#9fb0c2' });
    }
    const b = $('#chart-emp-scatter');
    b.innerHTML = svg(w2, h2, s);
    bindTips(b);
  }

  // scatter diseño (tabla 1) vs captura 20x CCDS
  {
    const w2 = 560, h2 = 340, L2 = 54, R2 = 18, T2 = 16, B2 = 44;
    const xs = D.empirical.map((e) => e.design_ccds_pct * 100), ys = D.empirical.map((e) => e.cov20_ccds * 100);
    const x0 = Math.floor(Math.min(...xs) - 0.5), x1 = 101, y0 = Math.floor(Math.min(...ys) / 5) * 5 - 5, y1 = 100;
    const px = (v) => L2 + ((v - x0) / (x1 - x0)) * (w2 - L2 - R2);
    const py = (v) => h2 - B2 - ((v - y0) / (y1 - y0)) * (h2 - T2 - B2);
    let s = '';
    for (let t = Math.ceil(x0 / 2) * 2; t <= x1; t += 2) {
      s += `<line x1="${px(t)}" x2="${px(t)}" y1="${T2}" y2="${h2 - B2}" stroke="#1d2835"/>` + axisText(px(t), h2 - B2 + 18, t);
    }
    for (let t = Math.ceil(y0 / 5) * 5; t <= y1; t += 5) {
      s += `<line x1="${L2}" x2="${w2 - R2}" y1="${py(t)}" y2="${py(t)}" stroke="#1d2835"/>` + axisText(L2 - 8, py(t) + 4, t, { anchor: 'end' });
    }
    s += `<line x1="${L2}" x2="${w2 - R2}" y1="${h2 - B2}" y2="${h2 - B2}" stroke="#3a4858"/><line x1="${L2}" x2="${L2}" y1="${T2}" y2="${h2 - B2}" stroke="#3a4858"/>`;
    s += axisText((L2 + w2 - R2) / 2, h2 - 8, '% de CCDS incluido en el diseño (Tabla 1)', { fill: '#c9d1d9' });
    s += `<text x="14" y="${(T2 + h2 - B2) / 2}" fill="#c9d1d9" font-size="11" text-anchor="middle" transform="rotate(-90 14 ${(T2 + h2 - B2) / 2})">% CCDS capturado a 20× (40M reads)</text>`;
    for (const e of D.empirical) {
      const x = px(e.design_ccds_pct * 100), y = py(e.cov20_ccds * 100);
      const tp = `<b>${esc(e.kit)}</b><br>Diseño: ${(e.design_ccds_pct * 100).toFixed(2)} % de CCDS<br>Captura 20× CCDS: ${pct(e.cov20_ccds)}<br>Captura 10× CCDS: ${pct(e.cov10_ccds)}`;
      s += `<circle cx="${x}" cy="${y}" r="6" fill="${colorFor(e.manufacturer)}" fill-opacity="0.85" stroke="#0f1419" data-tip="${esc(tp)}"/>`;
      s += axisText(x + 8, y + 3, e.kit.replace('SureSelect Human All Exon ', 'SS ').replace('Hybridisation Panel ', '').replace('Enrichment', '').replace('Twist Biosciences', 'Twist'), { anchor: 'start', size: 9.5, fill: '#9fb0c2' });
    }
    const b = $('#chart-emp-design');
    b.innerHTML = svg(w2, h2, s);
    bindTips(b);
  }

  renderTableEmpirical();
}

function renderTableEmpirical() {
  const cols = [
    ['Kit', (e) => e.kit, 's'],
    ['Fabricante', (e) => e.manufacturer, 's'],
    ['Diana (Mb)', (e) => e.target_mb],
    ['Prof. (×)', (e) => e.depth],
    ['Fold-80', (e) => e.fold80_target],
    ['10× diana', (e) => e.cov10_target * 100],
    ['10× CCDS', (e) => e.cov10_ccds * 100],
    ['10× CCDS±25', (e) => e.cov10_ccds25 * 100],
    ['20× diana', (e) => e.cov20_target * 100],
    ['20× CCDS', (e) => e.cov20_ccds * 100],
    ['20× CCDS±25', (e) => e.cov20_ccds25 * 100],
    ['Diseño CCDS %', (e) => e.design_ccds_pct * 100],
    ['Secuenciador', (e) => e.sequencer, 's'],
  ];
  const rows = [...D.empirical].sort((a, b) => b.cov20_ccds - a.cov20_ccds);
  const th = cols.map((c) => `<th>${c[0]}</th>`).join('');
  const body = rows.map((e) => '<tr>' + cols.map((c, i) => {
    const v = c[1](e);
    let out;
    if (c[2] === 's') out = esc(v);
    else if (i >= 6 && i <= 11) out = v.toFixed(1);
    else if (i === 12) out = v.toFixed(2);
    else out = v;
    const st = i === 0 ? ' class="kitname"' : '';
    return `<td${st}>${i === 0 ? `<span class="swatch" style="background:${colorFor(e.manufacturer)}"></span>` : ''}${out}</td>`;
  }).join('') + '</tr>').join('');
  $('#tbl-emp').innerHTML = `<thead><tr>${th}</tr></thead><tbody>${body}</tbody>`;
}

// ------------------------------------------------------------------ gen
let geneListBuilt = false;
function ensureGeneList() {
  if (geneListBuilt) return;
  $('#gene-list').innerHTML = G.genes.map((g) => `<option value="${g}"></option>`).join('');
  const sel = $('#missing-kit');
  sel.innerHTML = D.kits.map((k) => `<option value="${k.id}">${esc(k.kit)}</option>`).join('');
  sel.value = 'Exome-Agilent_V6';
  geneListBuilt = true;
}

const VENDOR_BY_KIT = () => Object.fromEntries(D.kits.map((k) => [k.id, k.vendor]));

function renderGene() {
  ensureGeneList();
  const q = $('#gene-input').value.trim().toUpperCase();
  const box = $('#gene-bars');
  if (!q) { box.innerHTML = '<div class="note">Escribe un símbolo génico para ver su cobertura.</div>'; $('#gene-info').textContent = ''; return; }
  const idx = G.genes.indexOf(q);
  if (idx < 0) {
    // intentar prefijo
    const cand = G.genes.filter((g) => g.startsWith(q)).slice(0, 5);
    box.innerHTML = `<div class="note">No existe el gen <b>${esc(q)}</b>.${cand.length ? ' ¿Quizá: ' + cand.map((c) => `<a href="#" data-g="${c}">${c}</a>`).join(', ') + '?' : ''}</div>`;
    box.querySelectorAll('a[data-g]').forEach((a) => a.addEventListener('click', (ev) => { ev.preventDefault(); $('#gene-input').value = a.dataset.g; renderGene(); }));
    $('#gene-info').textContent = '';
    return;
  }
  const bp = G.cds_bp[idx];
  $('#gene-info').innerHTML = `<b>${q}</b> · CDS canónico: ${bp.toLocaleString('es')} pb`;
  const vb = VENDOR_BY_KIT();
  const rows = G.kits.map((k) => ({ kit: k, pct: G.pct[k][idx], vendor: vb[k] })).sort((a, b) => b.pct - a.pct);
  box.innerHTML = rows.map((r) => {
    const c = r.pct === 100 ? '#3ddc97' : r.pct === 0 ? '#ff6b6b' : (r.pct >= 90 ? '#8fd16a' : r.pct >= 50 ? '#ffb454' : '#f06292');
    const label = D.kits.find((k) => k.id === r.kit).kit;
    return `<div class="gb" title="${esc(label)}">
      <div class="name" style="color:${colorFor(r.vendor)}">● <span style="color:#e6edf3">${esc(shortId(r.kit))}</span></div>
      <div class="track"><div class="fill" style="width:${r.pct}%;background:${c}"></div></div>
      <div class="val">${r.pct} %</div></div>`;
  }).join('');
}

function renderMissing() {
  ensureGeneList();
  const kit = $('#missing-kit').value;
  const n = parseInt($('#missing-n').value, 10);
  const arr = G.genes.map((g, i) => ({ g, i, p: G.pct[kit][i] }));
  arr.sort((a, b) => a.p - b.p || a.g.localeCompare(b.g));
  const zero = arr.filter((x) => x.p === 0).length;
  $('#missing-summary').textContent = `${zero} genes sin ninguna base del CDS cubierta en este diseño`;
  const rows = arr.slice(0, n).map((x) => `<tr><td>${esc(x.g)}</td><td>${G.cds_bp[x.i].toLocaleString('es')}</td><td>${x.p} %</td>
    <td><div class="track" style="height:10px;background:#101720;border-radius:3px;overflow:hidden"><div style="width:${x.p}%;height:100%;background:#ffb454"></div></div></td></tr>`).join('');
  $('#tbl-missing').innerHTML = `<thead><tr><th>Gen</th><th>CDS (pb)</th><th>Cobertura</th><th></th></tr></thead><tbody>${rows}</tbody>`;
}

// ------------------------------------------------------------------ cromosomas
const CHROMS = ['chr1','chr2','chr3','chr4','chr5','chr6','chr7','chr8','chr9','chr10','chr11','chr12','chr13','chr14','chr15','chr16','chr17','chr18','chr19','chr20','chr21','chr22','chrX','chrY'];

function heatColor(f) {
  // 0.7 -> rojo, 0.9 -> ámbar, 1.0 -> verde
  const t = Math.max(0, Math.min(1, (f - 0.7) / 0.3));
  const r = Math.round(214 + (61 - 214) * t);
  const g = Math.round(69 + (220 - 69) * t);
  const b = Math.round(69 + (151 - 69) * t);
  return `rgb(${r},${g},${b})`;
}

function renderHeat() {
  if (!D) return;
  const kits = D.kits;
  const cellW = 36, cellH = 22, left = 205, top = 34;
  const W = left + CHROMS.length * cellW + 12;
  const H = top + kits.length * cellH + 10;
  let g = '';
  CHROMS.forEach((c, j) => {
    g += `<text x="${left + j * cellW + cellW / 2}" y="${top - 10}" fill="#8ea0b3" font-size="10" text-anchor="middle" transform="rotate(-45 ${left + j * cellW + cellW / 2} ${top - 10})">${c.replace('chr', '')}</text>`;
  });
  kits.forEach((k, i) => {
    const y = top + i * cellH;
    g += axisText(left - 8, y + cellH / 2 + 4, shortId(k.id), { anchor: 'end', size: 10.5, fill: '#dbe4ee' });
    CHROMS.forEach((c, j) => {
      const f = D.chrom[k.id][c];
      const v = f === undefined ? 0 : f;
      const tp = `<b>${esc(k.kit)}</b><br>${c}: ${(v * 100).toFixed(2)} % del CDS cubierto`;
      g += `<rect x="${left + j * cellW}" y="${y}" width="${cellW - 2}" height="${cellH - 2}" rx="2" fill="${heatColor(v)}" data-tip="${esc(tp)}"/>`;
      if (v < 0.999) g += axisText(left + j * cellW + (cellW - 2) / 2, y + cellH / 2 + 3, Math.round(v * 100), { size: 8.5, fill: '#0f1419', weight: 600 });
    });
  });
  const box = $('#chart-heat');
  box.innerHTML = svg(W, H, g);
  bindTips(box);
}

// ------------------------------------------------------------------ init
async function init() {
  const [d, g] = await Promise.all([
    fetch('data/exome_data.json').then((r) => r.json()),
    fetch('data/genes_data.json').then((r) => r.json()),
  ]);
  D = d; G = g;
  $('#subtitle').textContent = `Comparativa de diseños de captura y rendimiento empírico sobre ${D.build} · ${D.kits.length} diseños · ${D.empirical.length} kits con datos empíricos`;
  initTabs();
  $('#onlywhole').addEventListener('change', renderPanorama);
  $('#emp-depth').addEventListener('change', renderEmpirical);
  $('#emp-region').addEventListener('change', renderEmpirical);
  $('#gene-input').addEventListener('input', renderGene);
  $('#missing-kit').addEventListener('change', renderMissing);
  $('#missing-n').addEventListener('change', renderMissing);
  renderPanorama();
  $('#sources').innerHTML = D.sources.map((s) => `<p><b>${esc(s.name)}</b> — <a href="${s.url}" target="_blank" rel="noreferrer">${esc(s.url)}</a><br>${esc(s.use)}</p>`).join('')
    + `<p class="note">Citas de las tablas: ${D.nar_tables.map(esc).join(' · ')}</p>`;
}

init().catch((e) => {
  document.body.insertAdjacentHTML('afterbegin', `<pre style="color:#ff6b6b;padding:20px">Error cargando datos: ${esc(e.message)}</pre>`);
});
