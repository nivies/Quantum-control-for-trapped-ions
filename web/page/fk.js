(function () {
  const NS = [1, 3, 5];
  const S = (window.fkState = window.fkState || { prot: 'P3', thr: 0.999, pn: 5, pp: 'P3', rn: 5 });
  const col = (i) => (dash.colors && dash.colors[i]) || 'currentColor';
  const nCol = (n) => col(NS.indexOf(n));
  const ROB = { escalera: 'var(--cds-chart-muted)', optimo: col(3), robusto: col(4) };
  const ROBN = { escalera: 'escalera', optimo: 'óptimo nominal', robusto: 'óptimo robusto' };
  const CH = { c: 'var(--color-fg-muted)', b: 'var(--fk-b)', r: 'var(--fk-r)' };
  const CHN = { c: 'carrier', b: 'azul', r: 'roja' };
  const SUP = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };
  const pow10 = (v) => { const e = Math.round(Math.log10(v)); return e === 0 ? '1' : '10' + String(e).split('').map((c) => SUP[c]).join(''); };
  const sci = (v) => (v <= 0 ? '0' : v >= 0.01 ? v.toFixed(3) : v.toExponential(1));

  // ---- leyendas y controles (solo estilos y escuchas fuera de los dibujos)
  const paint = (sel, c) => document.querySelectorAll(sel).forEach((e) => { e.style.borderTopColor = c; });
  NS.forEach((n) => paint('.fk-sw-n' + n, nCol(n)));
  paint('.fk-sw-esc', ROB.escalera); paint('.fk-sw-opt', ROB.optimo); paint('.fk-sw-rob', ROB.robusto);
  const bind = (id, key, conv, draw) => document.querySelectorAll('#' + id).forEach((e) => {
    e.value = String(S[key]);
    e.addEventListener('change', () => { S[key] = conv(e.value); dash.draw(draw); });
  });
  bind('sel-prot', 'prot', String, 'infid');
  bind('sel-thr', 'thr', Number, 'tmin');
  bind('sel-pn', 'pn', Number, 'pulsos');
  bind('sel-pp', 'pp', String, 'pulsos');
  bind('sel-rn', 'rn', Number, 'rob');

  // ---- utilidades de dibujo
  function ready(el, ids, empty) {
    const ds = ids.map((id) => dash.data(id));
    if (ds.some((d) => d.status === 'loading')) return null;
    el.classList.remove('dash-skeleton');
    if (ds.some((d) => d.status === 'error')) {
      const p = document.createElement('p');
      p.className = 'fk-note';
      p.textContent = 'No se pudieron cargar los datos de este gráfico.';
      el.replaceChildren(p);
      return null;
    }
    if (ds.some((d) => d.status !== 'ok')) { el.replaceChildren(); if (empty) el.textContent = '—'; return null; }
    return ds.map((d) => d.data);
  }
  function tipOf(box) {
    const t = document.createElement('div');
    t.className = 'fk-tip';
    t.hidden = true;
    box.appendChild(t);
    return {
      show(x, y, lines) {
        t.replaceChildren(...lines.map((s) => { const d = document.createElement('div'); d.textContent = s; return d; }));
        t.hidden = false;
        const bw = box.clientWidth, tw = t.offsetWidth;
        let left = x + 14;
        if (left + tw > bw) left = x - tw - 14;
        t.style.left = Math.max(0, left) + 'px';
        t.style.top = Math.max(0, y - 12) + 'px';
      },
      hide() { t.hidden = true; },
    };
  }
  function frame(el, H, m) {
    const W = Math.max(280, el.clientWidth || 600);
    el.replaceChildren();
    const svg = d3.select(el).append('svg').attr('viewBox', `0 0 ${W} ${H}`).attr('height', H)
      .attr('role', 'img').attr('aria-label', el.getAttribute('aria-label') || '');
    return { W, H, svg, m };
  }
  function nearest(pts, mx, my, maxd) {
    let best = null, bd = maxd * maxd;
    for (const p of pts) { const d = (p.px - mx) ** 2 + (p.py - my) ** 2; if (d < bd) { bd = d; best = p; } }
    return best;
  }

  // ---- valores sueltos en el texto
  dash.draw('val', (el) => {
    const d = dash.data(el.dataset.source);
    if (d.status === 'loading') return;
    el.classList.remove('dash-skeleton');
    if (d.status !== 'ok') { el.textContent = '—'; return; }
    const i = el.dataset.where.indexOf('=');
    const k = el.dataset.where.slice(0, i), v = el.dataset.where.slice(i + 1);
    const r = d.data.find((row) => String(row[k]) === v);
    const x = r ? r[el.dataset.field] : null;
    el.textContent = x === null || x === undefined ? '—' : String(x);
  });

  // ---- 1 - P_n frente a T
  dash.draw('infid', (el) => {
    const got = ready(el, ['pn_vs_t', 'tmin']);
    if (!got) return;
    const [rows, tm] = got;
    const P = S.prot;
    const W0 = Math.max(280, el.clientWidth || 600);
    const { W, H, svg } = frame(el, Math.round(Math.max(260, Math.min(380, W0 * 0.55))), null);
    const m = { t: 12, r: 14, b: 38, l: 46 };
    const x = d3.scaleLinear().domain([0, 82]).range([m.l, W - m.r]);
    const y = d3.scaleLog().domain([1e-8, 1]).range([H - m.b, m.t]).clamp(true);
    const yt = [1e-8, 1e-6, 1e-4, 1e-2, 1];
    svg.append('g').attr('class', 'grid').selectAll('line').data(yt).join('line')
      .attr('x1', m.l).attr('x2', W - m.r).attr('y1', y).attr('y2', y);
    svg.append('g').attr('class', 'axis').attr('transform', `translate(0,${H - m.b})`)
      .call(d3.axisBottom(x).ticks(W < 420 ? 4 : 8).tickSizeOuter(0));
    svg.append('g').attr('class', 'axis').attr('transform', `translate(${m.l},0)`)
      .call(d3.axisLeft(y).tickValues(yt).tickFormat(pow10).tickSizeOuter(0));
    svg.append('text').attr('x', W - m.r).attr('y', H - 4).attr('text-anchor', 'end').text('T (µs)');
    const pts = [];
    const line = d3.line().x((d) => x(d.T_us)).y((d) => y(Math.max(d.infidelidad, 1e-8)));
    NS.forEach((n) => {
      const lad = tm.find((r) => r.protocolo === P && r.n === n);
      if (lad) {
        svg.append('line').attr('x1', x(lad.T_escalera_us)).attr('x2', x(lad.T_escalera_us))
          .attr('y1', m.t).attr('y2', H - m.b).style('stroke', nCol(n)).attr('stroke-width', 1.5)
          .attr('stroke-dasharray', '2 4').attr('opacity', 0.8);
      }
      ['Pulsos libres', 'Mejor V1–V4 (documento)'].forEach((met) => {
        const s = rows.filter((r) => r.protocolo === P && r.n === n && r.metodo === met).sort((a, b) => a.T_us - b.T_us);
        const free = met === 'Pulsos libres';
        svg.append('path').datum(s).attr('d', line).attr('fill', 'none').style('stroke', nCol(n))
          .attr('stroke-width', 2).attr('stroke-dasharray', free ? null : '6 4').attr('opacity', free ? 1 : 0.75);
        svg.append('g').selectAll('circle').data(s).join('circle')
          .attr('cx', (d) => x(d.T_us)).attr('cy', (d) => y(Math.max(d.infidelidad, 1e-8))).attr('r', free ? 3.5 : 4)
          .style('fill', free ? nCol(n) : 'var(--color-panel)').style('stroke', nCol(n)).attr('stroke-width', free ? 0 : 2);
        s.forEach((d) => pts.push({ px: x(d.T_us), py: y(Math.max(d.infidelidad, 1e-8)), d, met }));
      });
    });
    const tip = tipOf(el);
    svg.append('rect').attr('x', m.l).attr('y', m.t).attr('width', W - m.l - m.r).attr('height', H - m.t - m.b)
      .attr('fill', 'transparent')
      .on('pointermove', (ev) => {
        const [mx, my] = d3.pointer(ev);
        const p = nearest(pts, mx, my, 28);
        if (!p) return tip.hide();
        const lad = tm.find((r) => r.protocolo === P && r.n === p.d.n);
        tip.show(p.px, p.py, [`|${p.d.n}⟩ · ${P} · T = ${p.d.T_us} µs`,
          `${p.met === 'Pulsos libres' ? 'Pulsos libres' : 'Mejor V1–V4'}: Pₙ = ${p.d.Pn.toFixed(6)}`,
          `1 − Pₙ = ${sci(p.d.infidelidad)}`, lad ? `Escalera: ${lad.T_escalera_us} µs` : '']);
      })
      .on('pointerleave', () => tip.hide());
  });

  // ---- tiempo mínimo
  dash.draw('tmin', (el) => {
    const got = ready(el, ['tmin']);
    if (!got) return;
    const [rows] = got;
    const sel = [];
    NS.forEach((n) => ['P1', 'P2', 'P3'].forEach((P) => {
      const r = rows.find((q) => q.n === n && q.protocolo === P && q.umbral === S.thr);
      if (r) sel.push(r);
    }));
    const band = 30;
    const { W, H, svg } = frame(el, sel.length * band + 44, null);
    const m = { t: 8, r: 92, b: 32, l: 74 };
    const xmax = d3.max(sel, (r) => Math.max(r.T_escalera_umbral_us, r.T_min_us || 0)) * 1.05;
    const x = d3.scaleLinear().domain([0, xmax]).range([m.l, W - m.r]);
    const yb = (i) => m.t + i * band;
    svg.append('g').attr('class', 'grid').selectAll('line').data(x.ticks(5)).join('line')
      .attr('x1', x).attr('x2', x).attr('y1', m.t).attr('y2', H - m.b);
    svg.append('g').attr('class', 'axis').attr('transform', `translate(0,${H - m.b})`)
      .call(d3.axisBottom(x).ticks(W < 420 ? 4 : 6).tickSizeOuter(0));
    svg.append('text').attr('x', W - m.r).attr('y', H - 4).attr('text-anchor', 'end').text('T (µs)');
    const tip = tipOf(el);
    sel.forEach((r, i) => {
      const y0 = yb(i);
      svg.append('text').attr('x', m.l - 8).attr('y', y0 + band / 2 + 4).attr('text-anchor', 'end').text(`|${r.n}⟩ · ${r.protocolo}`);
      if (r.T_min_us !== null) {
        svg.append('rect').attr('x', x(0)).attr('y', y0 + 6).attr('height', band - 12)
          .attr('width', Math.max(1, x(r.T_min_us) - x(0))).attr('rx', 4).style('fill', nCol(r.n));
      }
      svg.append('line').attr('x1', x(r.T_escalera_umbral_us)).attr('x2', x(r.T_escalera_umbral_us))
        .attr('y1', y0 + 2).attr('y2', y0 + band - 2).style('stroke', 'var(--color-fg)').attr('stroke-width', 2.5);
      const lab = r.T_min_us === null ? 'no alcanzado' : `${r.T_min_us} µs`;
      svg.append('text').attr('x', x(Math.max(r.T_min_us || 0, r.T_escalera_umbral_us)) + 8).attr('y', y0 + band / 2 + 4).text(lab);
      svg.append('rect').attr('x', 0).attr('y', y0).attr('width', W).attr('height', band).attr('fill', 'transparent')
        .on('pointermove', (ev) => {
          const [mx] = d3.pointer(ev);
          tip.show(mx, y0, [`|${r.n}⟩ · ${r.protocolo} · Pₙ ≥ ${r.umbral}`, `Pulsos libres: ${lab}`,
            `Escalera ajustada al umbral: ${r.T_escalera_umbral_us} µs`, `Escalera completa (Pₙ = 1): ${r.T_escalera_us} µs`,
            r.diferencia_pct === null ? '' : `Diferencia: ${r.diferencia_pct > 0 ? '+' : ''}${r.diferencia_pct} %`]);
        })
        .on('pointerleave', () => tip.hide());
    });
  });

  // ---- pulsos
  dash.draw('pulsos', (el) => {
    const got = ready(el, ['pulsos']);
    if (!got) return;
    const rows = got[0].filter((r) => r.n === S.pn && r.protocolo === S.pp);
    const chans = ['c', 'b', 'r'].filter((c) => rows.some((r) => r.canal === c));
    if (!rows.length) { el.replaceChildren(); el.textContent = '—'; return; }
    const lane = 78;
    const { W, H, svg } = frame(el, chans.length * lane + 40, null);
    const m = { t: 6, r: 12, b: 32, l: 64 };
    const tmax = d3.max(rows, (r) => r.t_us) + 0.1;
    const x = d3.scaleLinear().domain([0, tmax]).range([m.l, W - m.r]);
    svg.append('g').attr('class', 'axis').attr('transform', `translate(0,${H - m.b})`)
      .call(d3.axisBottom(x).ticks(W < 420 ? 4 : 8).tickSizeOuter(0));
    svg.append('text').attr('x', W - m.r).attr('y', H - 4).attr('text-anchor', 'end').text('t (µs)');
    const series = {};
    chans.forEach((c, k) => {
      const s = rows.filter((r) => r.canal === c).sort((a, b) => a.t_us - b.t_us);
      series[c] = s;
      const y0 = m.t + k * lane, h = lane - 16;
      const y = d3.scaleLinear().domain([0, 1]).range([y0 + h, y0]);
      svg.append('line').attr('class', 'grid').attr('x1', m.l).attr('x2', W - m.r).attr('y1', y(1)).attr('y2', y(1))
        .style('stroke', 'var(--cds-chart-grid)').attr('stroke-dasharray', '3 3');
      svg.append('line').attr('x1', m.l).attr('x2', W - m.r).attr('y1', y(0)).attr('y2', y(0)).style('stroke', 'var(--cds-chart-axis)');
      const area = d3.area().curve(d3.curveStep).x((d) => x(d.t_us)).y0(y(0)).y1((d) => y(d.amplitud));
      svg.append('path').datum(s).attr('d', area).style('fill', CH[c]).attr('fill-opacity', 0.16);
      svg.append('path').datum(s).attr('d', area.lineY1()).attr('fill', 'none').style('stroke', CH[c]).attr('stroke-width', 2);
      svg.append('text').attr('x', m.l - 8).attr('y', y(0.5) + 4).attr('text-anchor', 'end').text(CHN[c]);
      if (k === 0) svg.append('text').attr('x', m.l - 8).attr('y', y(1) + 4).attr('text-anchor', 'end').text('Ω_max');
    });
    const tip = tipOf(el);
    svg.append('rect').attr('x', m.l).attr('y', 0).attr('width', W - m.l - m.r).attr('height', H - m.b).attr('fill', 'transparent')
      .on('pointermove', (ev) => {
        const [mx, my] = d3.pointer(ev);
        const t = x.invert(mx);
        const s0 = series[chans[0]];
        const i = d3.minIndex(s0, (d) => Math.abs(d.t_us - t));
        tip.show(mx, my, [`t = ${s0[i].t_us.toFixed(1)} µs`, ...chans.map((c) => `${CHN[c]}: ${(series[c][i].amplitud).toFixed(3)} Ω_max`)]);
      })
      .on('pointerleave', () => tip.hide());
  });

  // ---- funciones de Wigner
  dash.draw('wig', (el) => {
    const got = ready(el, ['wigner']);
    if (!got) return;
    const n = Number(el.dataset.n);
    const rows = got[0].filter((r) => r.n === n && r.protocolo === 'P3');
    if (!rows.length) { el.replaceChildren(); el.textContent = '—'; return; }
    const xs = [...new Set(rows.map((r) => r.x))].sort((a, b) => a - b);
    const ps = [...new Set(rows.map((r) => r.p))].sort((a, b) => a - b);
    const ix = new Map(xs.map((v, i) => [v, i])), ip = new Map(ps.map((v, i) => [v, i]));
    const nx = xs.length, np = ps.length;
    const grid = new Float64Array(nx * np);
    rows.forEach((r) => { grid[(np - 1 - ip.get(r.p)) * nx + ix.get(r.x)] = r.W; });
    const cs = getComputedStyle(el);
    const cB = d3.color(cs.getPropertyValue('--fk-b').trim()) || d3.rgb(42, 111, 219);
    const cR = d3.color(cs.getPropertyValue('--fk-r').trim()) || d3.rgb(214, 64, 78);
    const cM = d3.color(cs.getPropertyValue('--fk-mid').trim()) || d3.rgb(239, 239, 239);
    const lo = d3.interpolateRgb(cM, cB), hi = d3.interpolateRgb(cM, cR);
    const lim = 1 / Math.PI;
    el.replaceChildren();
    const cv = document.createElement('canvas');
    cv.width = nx; cv.height = np;
    cv.setAttribute('role', 'img');
    cv.setAttribute('aria-label', el.getAttribute('aria-label') || '');
    const ctx = cv.getContext('2d');
    const img = ctx.createImageData(nx, np);
    for (let k = 0; k < grid.length; k++) {
      const t = Math.max(-1, Math.min(1, grid[k] / lim));
      const c = d3.rgb(t < 0 ? lo(-t) : hi(t));
      img.data[4 * k] = c.r; img.data[4 * k + 1] = c.g; img.data[4 * k + 2] = c.b; img.data[4 * k + 3] = 255;
    }
    ctx.putImageData(img, 0, 0);
    el.appendChild(cv);
    const tip = tipOf(el);
    cv.addEventListener('pointermove', (ev) => {
      const r = cv.getBoundingClientRect();
      const i = Math.min(nx - 1, Math.max(0, Math.floor((ev.clientX - r.left) / r.width * nx)));
      const j = Math.min(np - 1, Math.max(0, Math.floor((ev.clientY - r.top) / r.height * np)));
      tip.show(ev.clientX - r.left, ev.clientY - r.top, [`x = ${xs[i].toFixed(2)}, p = ${ps[np - 1 - j].toFixed(2)}`, `W = ${grid[j * nx + i].toFixed(4)}`]);
    });
    cv.addEventListener('pointerleave', () => tip.hide());
  });

  // ---- robustez
  dash.draw('rob', (el) => {
    const got = ready(el, ['robustez']);
    if (!got) return;
    const rows = got[0].filter((r) => r.n === S.rn);
    if (!rows.length) { el.replaceChildren(); el.textContent = '—'; return; }
    const W0 = Math.max(280, el.clientWidth || 600);
    const { W, H, svg } = frame(el, Math.round(Math.max(240, Math.min(340, W0 * 0.5))), null);
    const m = { t: 12, r: 14, b: 38, l: 46 };
    const x = d3.scaleLinear().domain([-0.05, 0.05]).range([m.l, W - m.r]);
    const lowest = Math.max(1e-9, d3.min(rows, (r) => Math.max(r.infidelidad, 1e-9)));
    const y = d3.scaleLog().domain([Math.pow(10, Math.floor(Math.log10(lowest))), 1]).range([H - m.b, m.t]).clamp(true);
    const yt = d3.range(Math.floor(Math.log10(lowest)), 1).filter((e) => e % 2 === 0).map((e) => Math.pow(10, e));
    svg.append('g').attr('class', 'grid').selectAll('line').data(yt).join('line')
      .attr('x1', m.l).attr('x2', W - m.r).attr('y1', y).attr('y2', y);
    svg.append('g').attr('class', 'axis').attr('transform', `translate(0,${H - m.b})`)
      .call(d3.axisBottom(x).ticks(5).tickFormat((v) => (v > 0 ? '+' : '') + Math.round(v * 100) + ' %').tickSizeOuter(0));
    svg.append('g').attr('class', 'axis').attr('transform', `translate(${m.l},0)`)
      .call(d3.axisLeft(y).tickValues(yt).tickFormat(pow10).tickSizeOuter(0));
    svg.append('text').attr('x', W - m.r).attr('y', H - 4).attr('text-anchor', 'end').text('error relativo de amplitud');
    const pts = [];
    const line = d3.line().x((d) => x(d.error_amp)).y((d) => y(Math.max(d.infidelidad, 1e-9)));
    ['escalera', 'optimo', 'robusto'].forEach((k) => {
      const s = rows.filter((r) => r.pulso === k).sort((a, b) => a.error_amp - b.error_amp);
      svg.append('path').datum(s).attr('d', line).attr('fill', 'none').style('stroke', ROB[k]).attr('stroke-width', 2);
      s.forEach((d) => pts.push({ px: x(d.error_amp), py: y(Math.max(d.infidelidad, 1e-9)), d, k }));
    });
    const tip = tipOf(el);
    svg.append('rect').attr('x', m.l).attr('y', m.t).attr('width', W - m.l - m.r).attr('height', H - m.t - m.b)
      .attr('fill', 'transparent')
      .on('pointermove', (ev) => {
        const [mx, my] = d3.pointer(ev);
        const p = nearest(pts, mx, my, 28);
        if (!p) return tip.hide();
        tip.show(p.px, p.py, [`${ROBN[p.k]} · |${p.d.n}⟩ · T = ${p.d.T_us} µs`,
          `error de amplitud ${(p.d.error_amp * 100).toFixed(1)} %`, `Pₙ = ${p.d.Pn.toFixed(6)} · 1 − Pₙ = ${sci(p.d.infidelidad)}`]);
      })
      .on('pointerleave', () => tip.hide());
  });

  // ---- tablas
  function table(el, id, cols, sortKeys) {
    const d = dash.data(id);
    if (d.status !== 'ok') { el.replaceChildren(); return; }
    const rows = d.data.slice().sort((a, b) => {
      for (const k of sortKeys) { if (a[k] < b[k]) return -1; if (a[k] > b[k]) return 1; }
      return 0;
    });
    el.replaceChildren(...rows.map((r) => {
      const tr = document.createElement('tr');
      tr.dataset.key = r.id;
      cols.forEach((c) => { const td = document.createElement('td'); td.textContent = r[c] === null ? '—' : String(r[c]); tr.appendChild(td); });
      return tr;
    }));
  }
  dash.draw('tcomp', (el) => table(el, 'comparacion', ['protocolo', 'n', 'T_us', 'Pn_documento', 'Pn_libre', 'mejora'], ['protocolo', 'n', 'T_us']));
  dash.draw('tsel', (el) => table(el, 'seleccion', ['protocolo', 'n', 'T_us', 'Pn', 'Pn_N_mas_30', 'Pn_amp_menos2', 'Pn_amp_mas2', 'Pn_eta_menos2', 'Pn_eta_mas2'], ['n', 'protocolo']));
})();
