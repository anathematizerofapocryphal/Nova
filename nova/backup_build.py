"""Rebuild /home/user/nova/backup (bundled JSON per folder + scripts/notes + index.html) and files.json for publish_files.
Backup artifact slug: 3d5ac56e-4152-4c68-85b9-b77e487d0f16 ("Nova project backup")."""
import os, json, shutil, html
root = '/home/user/nova'; out = os.path.join(root, 'backup')
shutil.rmtree(out, ignore_errors=True); os.makedirs(out)
bund = {}
for dp, dn, fn in os.walk(root):
    dn[:] = [d for d in dn if not d.startswith('work') and d not in ('__pycache__', 't', 'backup')]
    for f in fn:
        p = os.path.join(dp, f); rel = os.path.relpath(p, root)
        top = rel.split(os.sep)[0] if os.sep in rel else 'root'
        if f.endswith('.json'):
            try: bund.setdefault(top, {})[rel] = json.load(open(p))
            except Exception: pass
        elif f.endswith(('.py', '.md', '.sh', '.txt', '.out')):
            d = os.path.join(out, 'files', os.path.dirname(rel)); os.makedirs(d, exist_ok=True); shutil.copy(p, d)
for k, v in bund.items():
    json.dump(v, open(os.path.join(out, f'data_{k}.json'), 'w'))
files = sorted(os.path.relpath(os.path.join(d, f), out) for d, _, fs in os.walk(out) for f in fs)
prog = html.escape(open(os.path.join(root, 'PROGRESS.md')).read())
tpl = open(os.path.join(root, 'backup_index_template.html')).read()
rows = ''.join(f'<li><a href="{html.escape(f)}">{html.escape(f)}</a> <span>{os.path.getsize(os.path.join(out, f))//1024} KB</span></li>' for f in files)
open(os.path.join(out, 'index.html'), 'w').write(tpl.replace('@@PROG@@', prog).replace('@@N@@', str(len(files))).replace('@@ROWS@@', rows))
json.dump([{'as': f, 'path': os.path.join(out, f)} for f in ['index.html'] + files], open(os.path.join(root, 'backup_files.json'), 'w'))
print(len(files) + 1, 'files')
