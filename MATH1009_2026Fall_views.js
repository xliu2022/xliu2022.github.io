(async function countCourseView() {
  const views = document.getElementById('page-views');
  const isLive = location.hostname === 'xliu2022.github.io';
  if (!isLive && !views) return;

  const action = isLive ? 'hit' : 'get';
  const counter = `https://countapi.mileshilliard.com/api/v1/${action}/xliu2022_github_io_math1009_2026fall`;
  try {
    const response = await fetch(counter, {
      cache: 'no-store',
      credentials: 'omit',
      referrerPolicy: 'no-referrer'
    });
    if (!views || !response.ok) return;

    const data = await response.json();
    const value = typeof data.value === 'string' ? Number(data.value) : data.value;
    if (!Number.isSafeInteger(value) || value < 0) return;
    views.textContent = '浏览量 ' + value.toLocaleString('zh-CN') + ' 次（含练习页）';
    views.hidden = false;
  } catch {
    // 计数服务不可用时隐藏浏览量。
  }
})();
