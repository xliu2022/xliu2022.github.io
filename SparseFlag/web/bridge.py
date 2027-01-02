"""Display and package review information without making admission decisions."""
import base64
import hashlib
import io
import json
from pathlib import Path
import zipfile

from sparseflag.audit41 import ResearchOnly, SCHEMA, retained_proof, summary
from sparseflag.verify41 import verify_bytes


def _json(value):
    return (json.dumps(value, ensure_ascii=False, allow_nan=False, indent=2) + '\n').encode('utf-8')


def headline(a, lang):
    candidate = a.get('upper') or '—'
    reviewed = a.get('reviewed_upper') or '—'
    if lang == 'zh':
        return f'候选上界 {candidate}   ·   已认证上界 {reviewed}'
    return f'Candidate upper bound {candidate}   ·   Reviewed upper bound {reviewed}'


def pending(report):
    return bool(report.get('upper') and not report.get('eligible'))


def _standalone(core, reviewed, rows):
    """Only include a separate certificate after a new, graph-bound A3 check."""
    if not reviewed or core.get('schema') != SCHEMA:
        return None
    try:
        kept = retained_proof(core, rows)
        if kept.get('upper') != reviewed:
            return None
        raw = _json(kept)
        result = verify_bytes(raw, graph=rows, a3=True)['a3']
        if result['eligible'] and result['reviewed_upper'] == reviewed:
            return raw
    except (ResearchOnly, ValueError, KeyError, AssertionError):
        return None
    return None


def _guide(data, lang):
    zh = lang == 'zh'
    def t(a, b):
        return a if zh else b
    reason = data['reason']
    if zh and reason == 'No admitted proof of the submitted upper bound.':
        reason = '当前认证规则和已审记录均未覆盖这份候选证明。'
    lines = [t('SparseFlag V1.0　候选证明审查', 'SparseFlag V1.0   Candidate proof review'),
             '=' * 48, headline(data, lang),
             t('候选上界未获 A3 认证。', 'The candidate is outside A3 approval.'),
             t('禁止图  ', 'Forbidden graph  ') + data['matrix'],
             f"d = {data['level']}     B = {data['budget']}",
             t('候选证明方法  ', 'Candidate method  ') + str(data['method']),
             'A3   ' + str(data['status']) + '   ' + str(reason), '']
    if data['steps']:
        lines.append(t('原始搜索步骤及 JSON 位置', 'Core improvements and paths in candidate.json'))
        for step in data['steps']:
            lines.append(f"  d = {step['level']}    {step['upper']}    {step['method']}    {step['path']}")
    if data['held']:
        lines.extend(['', t('原始证明中需检查的步骤', 'Core steps flagged by the base review')])
        for item in data['held']:
            lines.append(f"  {item['path']}    {item['rule']}    {item['reason']}")
        if any(item['reason']=='legacy engines: tree' for item in data['held']):
            lines.append(t('tree 表示旧版树形证明。审查时先核对其每个分支使用的不等式和适用条件。',
                           'For a legacy tree proof, check the inequalities and hypotheses on each branch.'))
        lines.append(t('查看相应步骤的 evidence，逐条检查所用引理的条件及其推导。',
                       'Inspect the evidence at each listed path and check the hypotheses of the lemmas used.'))
    lines.extend(['', t('原始候选证书的机械回放', 'Mechanical replay of the original candidate'),
                  'python3 -ISB SparseFlag-Verify.pyz candidate.json --graph '+data['matrix']+' --replay-only',
                  t('回放成功只表示记录可重算。用 --a3 复核候选证书时，预期返回退出码 3。',
                    'Replay checks the recorded calculation. The candidate is expected to exit with code 3 under --a3.')])
    if data['separate_reviewed_certificate']:
        lines.extend(['', t('单独核验保留的上界', 'Check the retained upper bound independently'),
                      'python3 -ISB SparseFlag-Verify.pyz reviewed.json --graph '+data['matrix']+' --a3'])
    lines.extend(['', t('将核验程序放在这些文件所在的目录，或使用核验程序的完整路径。',
                        'Use the verifier in this directory or substitute its full path.'),
                  'SHA-256   candidate.json', data['candidate_file_sha256'], ''])
    return '\n'.join(lines).encode('utf-8')


def review_files(certificate, report, budget):
    """Keep the submitted bytes intact. Derive navigation only from this run."""
    if not pending(report):
        return {}
    raw = certificate.encode('utf-8')
    doc = json.loads(certificate)
    core = doc.get('base') or doc
    rows = '/'.join(doc.get('rows') or core['rows'])
    prefix = 'base.' if core is not doc else ''
    steps, held = [], []
    if core.get('schema') == SCHEMA:
        for i, step in enumerate(core['steps']):
            steps.append(dict(path=prefix+f'steps[{i}]', level=step.get('level'),
                              upper=step.get('upper'), method=step.get('method')))
        held = [dict(item, path=prefix+item['path']) for item in summary(core)['held']]
    reviewed = _standalone(core, report.get('reviewed_upper'), rows)
    data = {k:report.get(k) for k in ('upper','reviewed_upper','eligible','status','reason','log_power')}
    data.update(matrix=rows, level=doc.get('level',core.get('level')), budget=budget,
                method=doc.get('method'), steps=steps, held=held,
                candidate_file_sha256=hashlib.sha256(raw).hexdigest(),
                certificate_digest=report.get('sha256'),
                separate_reviewed_certificate=bool(reviewed))
    files = {'candidate.json':raw, 'review.json':_json(data),
             'review.zh.txt':_guide(data, 'zh'), 'review.en.txt':_guide(data, 'en')}
    if reviewed:
        files['reviewed.json'] = reviewed
    return files


def review_archive(certificate, report, budget):
    files = review_files(certificate, report, budget)
    if not files:
        return None
    out = io.BytesIO()
    with zipfile.ZipFile(out, 'w') as z:
        for name, content in files.items():
            z.writestr(zipfile.ZipInfo(name), content, compress_type=zipfile.ZIP_DEFLATED)
    return base64.b64encode(out.getvalue()).decode('ascii')


def export_review_files(dest, certificate, report, budget, lang):
    if not pending(report):
        return
    from html import escape
    folder = Path(dest)/'candidate-review'
    files = review_files(certificate, report, budget)
    folder.mkdir()
    for name, content in files.items():
        with (folder/name).open('xb') as output:
            output.write(content)
    index = Path(dest)/'index.html'
    label = '审查材料' if lang == 'zh' else 'Review files'
    link = f'<a href="candidate-review/review.{lang}.txt">{label}</a>'
    block = '<p><strong>'+escape(headline(report,lang))+'</strong> · '+link+'</p>'
    if index.is_file():
        page = index.read_text(encoding='utf-8')
        index.write_text(page.replace('<nav>',block+'<nav>',1), encoding='utf-8')

"""In-memory adapter for the unmodified SparseFlag V1.0 public worker."""
import contextlib
import hashlib
import io
import json
import sys
from sparseflag.size import server as public
from sparseflag.verify41 import verify_bytes
from sparseflag.audit41 import ResearchOnly


class Events:
    def __init__(self, notify):
        self.notify = notify
        self.result = None

    def write(self, chunk):
        if chunk.startswith('!'):
            self.notify(chunk[1:])
        elif chunk.strip():
            if self.result is not None:
                raise ValueError('Unexpected second result')
            self.result = chunk
        return len(chunk)

    def flush(self):
        pass


def preview(text):
    return json.dumps(public.matrix(text), ensure_ascii=False)


def compute(request, notify):
    query = public._job_query(json.loads(request))
    sink = Events(notify)
    with io.TextIOWrapper(io.BytesIO(json.dumps(query).encode()), encoding='utf8') as stream:
        saved = sys.stdin
        try:
            sys.stdin = stream
            with contextlib.redirect_stdout(sink):
                public._worker()
        finally:
            sys.stdin = saved
    if sink.result is None:
        raise ValueError('No solver result')
    return sink.result


def replay(certificate, matrix, budget=None):
    # Exact UTF-8 bytes preserved, including all large integer numerators.
    raw = certificate.encode('utf-8')
    try:
        out = verify_bytes(raw, graph=matrix, a3=True)
        passed = True
    except ResearchOnly:
        out = verify_bytes(raw, graph=matrix, replay_only=True)
        passed = False
    a3 = out['a3']
    extras=review_archive(certificate, a3, budget) if not passed and budget is not None else None
    return json.dumps(dict(reviewArchive=extras, sha256=hashlib.sha256(raw).hexdigest(),
                           upper=a3.get('reviewed_upper'), eligible=passed,
                           proposed=a3.get('upper'), digest=out.get('sha256')))



def execute(op, text, notify):
    try:
        if op == 'preview':
            return preview(text)
        if op == 'solve':
            return compute(text, notify)
        if op == 'verify':
            data = json.loads(text)
            return replay(data['certificate'],data['graph'],data.get('budget'))
        raise ValueError('Unknown operation')
    except (ValueError, LookupError, ArithmeticError, RecursionError, AssertionError) as exc:
        return json.dumps({'error': str(exc)[:500] or type(exc).__name__}, ensure_ascii=False)
