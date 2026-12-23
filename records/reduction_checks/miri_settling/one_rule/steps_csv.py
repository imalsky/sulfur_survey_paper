"""List what each paper does, for the steps asked about."""
import csv, collections, sys
r = list(csv.DictReader(open('/scratch/imalsky/miri_method/majority/miri_steps.csv')))
print(len(r), collections.Counter(x['step'] for x in r)); print(collections.Counter(x['category'] for x in r))
for s in sys.argv[1:]:
    print('=====', s)
    for x in r:
        if x['step'] == s: print(x['category'][:8], '|', x['paper'], '|', x['planet'], '|', x['our_visit'], '|', x['reduction'], '|', x['status'], '|', x['value'], '|', x['quote_verified'])
