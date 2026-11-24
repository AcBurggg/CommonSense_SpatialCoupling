#!/bin/bash
# table from a thresholds jsonl: q, kdist, r_hi, raw cost/LB (finite q), entropy-coded cost/LB
# usage: bash summarize.sh FILE [ND]
F=$1; ND=${2:-101}
sed 's/[{}"]//g' $F | tr ',' '\n' | awk -v nd=$ND -F: '
function H(lam,q,   m,lp,v,h,pm,M,i){ delete pm; M=int(lam+40*sqrt(lam+1)+60); lp=-lam;
  for(m=0;m<=M;m++){ if(m>0) lp+=log(lam)-log(m); v=exp(lp); i=(q>0? m%q : m); pm[i]+=v }
  h=0; for(i in pm) if(pm[i]>0) h-=pm[i]*log(pm[i]); return h/log(2) }
BEGIN{p=1/nd; LB=nd*(-(p*log(p)+(1-p)*log(1-p))/log(2))}
/^mode/{if(have) out(); have=1; kd=""; q=""; kb=""; r=""; it=""}
/^q:/{q=$2} /^kbar:/{kb=$2} /^r_hi:/{r=$2} /^iters_at_hi:/{it=$2}
/^kdist:/{kd=$2; for(i=3;i<=NF;i++) kd=kd ":" $i}
function out(){ raw=(q>0? sprintf("%.3f", r*log(q)/log(2)/LB) : "-");
  printf "| %s | %s | %.3f | %.2f | %s | %.3f | %s |\n", (q==0?"inf":q), kd, kb, r, raw, r*H(kb/r,q)/LB, it }
END{if(have) out()}'
