"""Per-task lock files so several queue lanes can share one task list without doing a task twice."""
import os
LK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "work", "locks"); os.makedirs(LK, exist_ok=True)
def _alive(pid):
    try:
        return "python" in open(f"/proc/{pid}/cmdline").read()
    except Exception:
        return False
def claim(tag):
    p = os.path.join(LK, tag.replace("/", "_").replace("|", "_") + ".lock")
    for _ in range(2):
        try:
            fd = os.open(p, os.O_CREAT | os.O_EXCL | os.O_WRONLY); os.write(fd, str(os.getpid()).encode()); os.close(fd)
            return p
        except FileExistsError:
            try:
                pid = int(open(p).read() or 0)
            except Exception:
                pid = 0
            if pid == os.getpid():
                return p
            if _alive(pid):
                return None
            os.remove(p)
    return None
def release(p):
    if p and os.path.exists(p):
        os.remove(p)
