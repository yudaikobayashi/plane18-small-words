# Undecided cases of order21_rest.md (each script sets itself to Idle priority via net5/idle.py; one thread each).
# Run at most 3 at a time.  Logs go to agents/o21_*.log
$py = "C:\Users\yudai\AppData\Local\Programs\Python\Python312\python.exe"
$d = "C:\Users\yudai\Documents\plane11-work\code18\agents"
$jobs = @(
  "o21_full.py sub4 --dual",      # 4-cycle pi, E in {QQQQ,QQQN,QQNN,QNQN} (then the two (12)(34) cases, already UNSAT)
  "o21_full.py flag7_4 --dual",   # a = (0,1,2,3), (0,1,2,4)
  "o21_full.py sub1 --dual",      # f = (0,1,2,3), (0,1,2,4)
  "o21_full.py flag7_1 --dual",   # 17 S-configurations
  "o21_full.py flag1 --dual"      # 17 S-configurations
)
$running = @()
foreach ($a in $jobs) {
  while (($running | Where-Object { -not $_.HasExited }).Count -ge 3) { Start-Sleep -Seconds 60 }
  $n = ($a -replace '\.py','' -replace ' --dual','' -replace ' ','_')
  $running += Start-Process -FilePath $py -ArgumentList "-u $d\$a" -RedirectStandardOutput "$d\$n.log" -RedirectStandardError "$d\$n.err" -NoNewWindow -PassThru
}
