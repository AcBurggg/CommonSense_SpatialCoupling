"""eth_table.py -- markdown table of the Ethereum-shape batches:  python eth_table.py eth4.jsonl [eth5.jsonl ...]"""
import io, json, sys
sys.stdout.reconfigure(encoding="utf-8")

NAMES = {
    '2:0.0683,3:0.3176,6:0.2831,8:0.0790,12:0.0745,16:0.0819,30:0.0837,50:0.0119': 'EA',
    '2:0.0667,3:0.3066,6:0.2874,8:0.0771,12:0.0287,16:0.1336,20:0.0023,30:0.0396,50:0.0477,100:0.0103': 'EC',
    '2:0.0410,3:0.3485,6:0.2216,8:0.1583,16:0.0781,20:0.0847,50:0.0627,100:0.0051': 'EG',
    '3:0.4101,6:0.1505,8:0.2203,16:0.0484,20:0.1046,50:0.0613,100:0.0047': 'EH',
}
print('| mix | η1 | damp | seed | exact | KB | × limit | messages |')
print('|---|---|---|---|---|---|---|---|')
for fn in sys.argv[1:]:
    for line in io.open(fn, encoding='utf-8'):
        line = line.strip()
        if not line.startswith('{'):
            continue
        d = json.loads(line)
        hist = json.dumps(d['msgs_hist']).replace('"', '')
        print('| %s | %.2f | %s | %d | %d/%d | %.3f | %.3f | %.2f %s |' % (
            NAMES.get(d.get('kd0', ''), '?'), d['eta0'], ('%.1f' % d['damp']) if 'damp' in d else '0', d['seed'],
            d['ok'], d['trials'], d['avg_KB'], d['over_lb'], d['avg_msgs'], hist))
