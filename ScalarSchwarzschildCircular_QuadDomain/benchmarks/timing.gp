# usage: gnuplot -e "dat='timing_withChebEnhance.dat'; out='timing_QuadDomain_withChebEnhance'" timing.gp
#        gnuplot -e "dat='timing_noChebEnhance.dat';   out='timing_QuadDomain_noChebEnhance'"   timing.gp
# noChebEnhance: spectral derivatives via Chebyshev transforms (up to commit 79f1cfe); withChebEnhance: differentiation matrices (ac0c8e7)
# columns: 1 N, 2 n, 3 bw, 4 tot0, 5 jac0, 6 lu0, 7 tot1, 8 jac1, 9 lu1, 10 tot2, 11 pc, ..., 19 speedup_newLU, 20 speedup_BiCGStab
OLD = '#eb6834'; NEW = '#1baf7a'; BI = '#2a78d6'; INK = '#3d3d3a'; MUTED = '#8a8a85'; GRID = '#e4e3de'
set style line 1 lc rgb OLD lw 2 pt 7 ps 0.9
set style line 2 lc rgb NEW lw 2 pt 9 ps 1.0
set style line 3 lc rgb BI  lw 2 pt 5 ps 0.9
set style line 4 lc rgb OLD lw 1.2 dt 2 pt 6 ps 0.7
set style line 5 lc rgb NEW lw 1.2 dt 2 pt 8 ps 0.8
set style line 6 lc rgb INK lw 1.0 dt 3 pt 0
set style line 9 lc rgb GRID lw 0.8
set border 3 lc rgb MUTED; set tics nomirror textcolor rgb INK
set grid ytics ls 9 back
set datafile missing 'nan'
do for [T in "pdf png"] {
  if (T eq "pdf") { set terminal pdfcairo size 10in,4.2in font "Helvetica,11"; set output out.'.pdf' } \
  else { set terminal pngcairo size 1500,630 font "Helvetica,15"; set output out.'.png' }
  set multiplot layout 1,2 title "m-mode scalar self-force, Schwarzschild, 4 domains (r_0 = 10M, m = 2): wall time for one solve" font ",13"
  set key top left Left reverse noautotitle textcolor rgb INK samplen 2.5 spacing 1.15
  set logscale y; set format y "10^{%L}"
  set xlabel "N  (N_1 = N/2, N_2 = N per domain)"; set ylabel "wall time [s]"
  set xrange [8:82]; set yrange [0.01:10000]
  plot dat u 1:4  w lp ls 1 t "Method 1, original spectral Jacobian + dense LU", \
       dat u 1:5  w lp ls 4 t "   of which Jacobian assembly", \
       dat u 1:7  w lp ls 2 t "Method 1, local spectral Jacobian + dense LU", \
       dat u 1:8  w lp ls 5 t "   of which Jacobian assembly", \
       dat u 1:6  w l  ls 6 t "   dense LU (both)", \
       dat u 1:10 w lp ls 3 t "Method 2, BiCGStab + FD_6 preconditioner"
  set format y "%g"
  set ylabel "speed-up relative to original method 1"; set xrange [8:42]; set yrange [0.8:200]
  set key top left
  plot dat u 1:20 w lp ls 3 t "Method 2, BiCGStab", \
       dat u 1:($1==10 ? 1.5*$20 : $20):(sprintf("%.0f×", $20)) w labels offset 0,1 textcolor rgb INK notitle, \
       dat u 1:19 w lp ls 2 t "Method 1, local Jacobian", \
       dat u 1:19:(sprintf("%.1f×", $19)) w labels offset 0,-1.1 textcolor rgb INK notitle
  unset multiplot
}
