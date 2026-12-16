import json, urllib.request, urllib.error
def get(u):
    try:
        r = urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent': 'check'}), timeout=30)
        return r.status, json.loads(r.read().decode())
    except urllib.error.HTTPError as e:
        return e.code, None
    except Exception as e:
        return 'error ' + str(e)[:60], None
s, g = get('https://api.github.com/repos/Maxwellgbaju/Pangenome_trypanosoma')
print('GitHub repo status:', s, '| private:', (g or {}).get('private'))
s, c = get('https://api.github.com/repos/Maxwellgbaju/Pangenome_trypanosoma/contents')
print('GitHub top-level items:', [x['name'] for x in c][:15] if c else s)
s, z = get('https://zenodo.org/api/records/25107106')
if z:
    print('Zenodo status:', s, '| state:', z.get('status'), '| files:', len(z.get('files', [])), '| doi:', z.get('doi'))
else:
    print('Zenodo status:', s, '(not published yet if 404 or 403)')
