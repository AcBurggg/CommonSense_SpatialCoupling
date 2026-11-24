import sys,json
# compare.py a.jsonl b.jsonl : compare every key of the first file's lines (except avg_secs, tag, bin, args)
# with the same-index line in the second file
A=[json.loads(l) for l in open(sys.argv[1]) if l.strip()]
B=[json.loads(l) for l in open(sys.argv[2]) if l.strip()]
allok=True
for i,(a,b) in enumerate(zip(A,B)):
    diff=[k for k in a if k not in ('avg_secs','tag','bin','args') and a.get(k)!=b.get(k)]
    print(i, a.get('tag',''), 'IDENTICAL' if not diff else 'DIFF '+str([(k,a.get(k),b.get(k)) for k in diff][:6]), '(%d keys)'%len(a))
    allok&=not diff
print('ALL IDENTICAL' if allok and len(A)==len(B) else 'MISMATCH')
