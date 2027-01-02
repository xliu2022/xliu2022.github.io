"""In-memory adapter for the shared SparseFlag V1.0.2 public worker."""
import contextlib
import hashlib
import io
import json
import sys
from sparseflag.size import server as public
from sparseflag.verify41 import verify_bytes
from sparseflag.audit41 import ResearchOnly
from sparseflag.size.review_output import review_archive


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
