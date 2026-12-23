import json,sys
for c in json.load(open(sys.argv[1]))['cells']:
    s=''.join(c['source'])
    print('##' if c['cell_type']=='markdown' else '>>', s[:2500]); print()
