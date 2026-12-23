"""Coverage counts by family: near / soft / far / no target, for the problems the verifier can score."""
import csv,collections
P=list(csv.DictReader(open('data/progress.csv')))
T={r['instance_id']:r for r in csv.DictReader(open('data/targets.csv'))}
def cls(i):
    r=T.get(i)
    if r is None: return 'none'
    if r['room']=='': return 'norecord'
    c=r['room_percent_of_correlation']
    if c!='': c=float(c); return 'near' if c<1 else 'far' if c>5 else 'soft'
    p=float(r['room_percent']); return 'near' if p<.1 else 'far' if p>.5 else 'soft'
C=collections.defaultdict(collections.Counter); U=collections.Counter(); S=collections.defaultdict(collections.Counter)
for r in P:
    if r['verifier_can_score']!='True': U[r['family']]+=1; continue
    C[r['family']][cls(r['instance_id'])]+=1; S[r['family']][r['stage']]+=1
if __name__=='__main__':
    tot=collections.Counter()
    for f in sorted(C,key=lambda f:-sum(C[f].values())):
        print('%-18s %4d scorable | near %3d soft %3d far %3d none %3d no record %2d | %s | unscorable %d'%(f,sum(C[f].values()),*[C[f][k] for k in('near','soft','far','none','norecord')],dict(S[f]),U[f])); tot.update(C[f])
    print('total',dict(tot),sum(tot.values())); print('unscorable',dict(U),sum(U.values()))
