import json,sys
for l in open(sys.argv[1]):
    r=json.loads(l); x=r['res']
    tot=x['avg_first_all_KB']+x['avg_r1_KB']+x['avg_rest_KB']
    det=x['trials']-x['success']-x['silent_errors']
    s='%-22s seed %s r3view: ok %d/%d sil %d det %d rnd %.2f KB %.3f (first %.3f r1 %.3f r2 %.3f)'%(r['tag'],x['seed'],x['success'],x['trials'],x['silent_errors'],det,x['avg_rounds'],tot,x['avg_first_all_KB'],x['avg_r1_KB'],x['avg_r2_KB'])
    if 'h_KB' in x:
        s+='\n   HONEST ok %d/%d sil %d gaveup %d firsttry %d retried %d aborts %d det %d | KB %.3f (x%.3f LB) msgs %.2f | pre %.3f first %.3f r1 %.3f r2 %.3f rest %.3f ack %.4f wasted %.3f | d1 %.3f dp0 %.3f d2 %.3f eff %.2f'%(
          x['h_success'],x['h_trials'],x['h_silent'],x['h_gaveup'],x['h_first_try_ok'],x['h_retried'],x['h_aborts'],x['h_detected'],x['h_KB'],x['h_over_lb'],x['h_msgs'],
          x['h_pre_KB'],x['h_first_KB'],x['h_r1_KB'],x['h_r2_KB'],x['h_rest_KB'],x['h_ack_KB'],x['h_wasted_KB'],x['h_d1_rms'],x['h_dp0_rms'],x['h_d2_rms'],x['h_eff_ratio'])
    print(s)
