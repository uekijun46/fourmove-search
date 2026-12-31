r=$1; cd /home/claude/w16; rm -rf wv$r; REP=$r timeout 500 python3 /tmp/tight/anim_tight.py wv$r > /tmp/tight/v$r.log 2>&1
echo "REP $r done $(ls wv$r | grep -c state) swing $(grep -c SWING /tmp/tight/v$r.log) old $(grep -c 'old scene' /tmp/tight/v$r.log) refused $(grep -c refused /tmp/tight/v$r.log) spread $(grep -c 'spread\|new layout ' /tmp/tight/v$r.log) way $(grep 'slack:' /tmp/tight/v$r.log | awk '{for(i=1;i<=NF;i++) if($i=="way"){s+=$(i+1); if($(i+1)>m)m=$(i+1)}} END{print s,m}')"
python3 /tmp/tight/step.py wv$r
