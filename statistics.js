(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const site = document.documentElement.dataset.site === 'course' ? 'math1009_2026fall' : 'homepage';
  const api = 'https://countapi.mileshilliard.com/api/v1/get/xliu2022_github_io_' + site + '_';
  const dayMs = 86400000;
  const beijingNow = () => Date.now() + 8 * 3600000;
  const dayNow = () => Math.floor(beijingNow() / dayMs);
  const start = Date.UTC(2026, 11, 31) / dayMs;
  const iso = day => new Date(day * dayMs).toISOString().slice(0, 10);
  const short = day => iso(day).slice(5).replace('-', '/');
  const daysTo = (end, n) => Array.from({length: n}, (_, i) => end - n + 1 + i);
  const number = new Intl.NumberFormat('zh-CN');
  const counts = new Map();
  let today = dayNow();
  let end = today;
  let span = 7;
  let focus = end;

  // A missing key means no recorded visits. A failed read is never a zero.
  async function read(day) {
    const controller = new AbortController();
    const timeout = setTimeout(() => controller.abort(), 9000);
    try {
      const response = await fetch(api + iso(day).replace(/-/g, ''), {
        credentials: 'omit', referrerPolicy: 'no-referrer', cache: 'no-store', signal: controller.signal
      });
      const data = await response.json();
      if (response.status === 404 && data.error === 'Key not found') return 0;
      if (!response.ok) return null;
      const value = typeof data.value === 'string' && /^\d+$/.test(data.value)
        ? Number(data.value) : data.value;
      return Number.isSafeInteger(value) && value >= 0 ? value : null;
    } catch {
      return null;
    } finally {
      clearTimeout(timeout);
    }
  }

  function format(value) {
    if (value === null) return '未加载';
    if (value === undefined) return '…';
    return number.format(value);
  }

  function total(last, n) {
    const days = daysTo(last, n).filter(d => d >= start);
    if (!days.length) return '—';
    const values = days.map(d => counts.get(d));
    if (values.includes(null)) return '未加载';
    if (values.includes(undefined)) return '…';
    return number.format(values.reduce((a, b) => a + b, 0));
  }

  function render() {
    $('today').textContent = total(today, 1);
    $('yesterday').textContent = total(today - 1, 1);
    $('week').textContent = total(today, 7);
    $('month').textContent = total(today, 30);
    const days = daysTo(end, span);
    $('warning').hidden = ![...daysTo(today, 30), ...days].some(d => counts.get(d) === null);
    $('range').textContent = iso(days[0]) + ' – ' + iso(end);
    $('latest').hidden = end === today;
    $('breakdown').replaceChildren();
    for (const d of days.reverse()) {
      if (d < start) continue;
      const row = $('breakdown').insertRow();
      row.insertCell().textContent = iso(d);
      row.insertCell().textContent = '周' + '日一二三四五六'[new Date(d * dayMs).getUTCDay()];
      row.insertCell().textContent = format(counts.get(d));
    }
    draw();
  }

  async function update(refresh = false) {
    const now = dayNow();
    if (refresh || now !== today) {
      if (end === today) end = now;
      today = now;
      counts.clear();
    }
    focus = end;
    for (const button of document.querySelectorAll('button')) button.disabled = true;
    $('stamp').textContent = '正在读取…';
    render();
    const days = [...new Set([...daysTo(today, 30).reverse(), ...daysTo(end, span).reverse()])];
    const queue = days.filter(d => d >= start && !counts.has(d));
    async function worker() {
      while (queue.length) {
        const d = queue.shift();
        counts.set(d, await read(d));
        if (d === today || d === today - 1) render();
      }
    }
    await Promise.all(Array.from({length: 4}, worker));
    render();
    $('stamp').textContent = '北京时间 ' + new Date(beijingNow()).toISOString().slice(11, 16);
    for (const button of document.querySelectorAll('button')) button.disabled = false;
    $('prev').disabled = end - span < start;
    $('next').disabled = end >= today;
  }

  const chart = $('chart');
  const left = 46, right = 22;
  const chartWidth = () => chart.clientWidth - left - right;

  function draw() {
    const width = chartWidth();
    const base = chart.clientHeight - 32;
    if (width <= 0 || base <= 0) return;
    const days = daysTo(end, span);
    const values = days.map(d => counts.get(d)).filter(Number.isFinite);
    const step = Math.max(1, Math.ceil(Math.max(0, ...values) / 4));
    const x = d => left + (d - days[0]) * width / (span - 1);
    const y = value => base - value * (base - 15) / (4 * step);
    chart.replaceChildren();
    function add(tag, attrs, label) {
      const node = document.createElementNS('http://www.w3.org/2000/svg', tag);
      for (const [name, v] of Object.entries(attrs)) node.setAttribute(name, v);
      if (label !== undefined) node.textContent = label;
      chart.appendChild(node);
    }
    for (let i = 0; i <= 4; i++) {
      const py = y(i * step);
      add('line', {x1: left, x2: left + width, y1: py, y2: py, stroke: 'var(--line)'});
      add('text', {x: left - 10, y: py + 4, 'text-anchor': 'end'}, number.format(i * step));
    }
    const labels = width >= 355 ? 7 : 4;
    for (let i = 0; i < labels; i++) {
      const day = days[Math.round(i * (span - 1) / (labels - 1))];
      add('text', {x: x(day), y: base + 24, 'text-anchor': 'middle'}, short(day));
    }
    if (days[0] < start) {
      const w = x(Math.min(start, end)) - left - width / (span - 1) / 2;
      if (w > 108) {
        add('text', {x: left + w / 2, y: y(2.5 * step) + 4, 'text-anchor': 'middle'}, short(start) + ' 前无记录');
      }
    }
    // Only join observations on consecutive days.
    let path = '', connected = false;
    for (const d of days) {
      const v = counts.get(d);
      if (!Number.isFinite(v)) {
        connected = false;
        continue;
      }
      path += (connected ? ' L' : ' M') + x(d) + ' ' + y(v);
      connected = true;
    }
    add('path', {d: path, stroke: 'var(--accent)', 'stroke-width': 2.4, fill: 'none', 'stroke-linejoin': 'round'});
    add('line', {x1: x(focus), x2: x(focus), y1: 12, y2: base, stroke: 'var(--accent)', opacity: .45, 'stroke-dasharray': '4 5'});
    for (const d of days) {
      const v = counts.get(d);
      if (!Number.isFinite(v)) continue;
      if (d === focus) add('circle', {cx: x(d), cy: y(v), r: 11, fill: 'var(--accent)', opacity: .17});
      add('circle', {cx: x(d), cy: y(v), r: d === focus ? 5 : span === 7 ? 3.6 : 2.4, fill: 'var(--accent)'});
    }
    const amount = counts.get(focus);
    $('reading').textContent = short(focus) + '   ' + (focus < start ? '—' : format(amount) + (Number.isFinite(amount) ? ' 次' : ''));
  }

  function inspect(event) {
    const px = event.clientX - chart.getBoundingClientRect().left - left;
    const fraction = Math.min(1, Math.max(0, px / chartWidth()));
    const selected = end - span + 1 + Math.round(fraction * (span - 1));
    if (selected !== focus) {
      focus = selected;
      draw();
    }
  }
  chart.addEventListener('pointerdown', inspect);
  chart.addEventListener('pointermove', inspect);
  chart.addEventListener('pointerleave', event => {
    if (event.pointerType === 'mouse') { focus = end; draw(); }
  });
  new ResizeObserver(draw).observe(chart);
  $('refresh').onclick = () => update(true);
  $('prev').onclick = () => { end -= span; update(); };
  $('next').onclick = () => { end = Math.min(today, end + span); update(); };
  $('latest').onclick = () => { end = today; update(); };
  for (const option of document.querySelectorAll('[data-days]')) {
    option.onclick = () => {
      span = Number(option.dataset.days);
      for (const button of document.querySelectorAll('[data-days]')) {
        button.setAttribute('aria-pressed', String(button === option));
      }
      end = today;
      update();
    };
  }
  update();
})();
