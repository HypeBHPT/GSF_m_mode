# usage: gnuplot -e "dat='timing.dat'; out='timing'" timing.gp
LU = '#eb6834'; BI = '#2a78d6'; INK = '#3d3d3a'; MUTED = '#8a8a85'; GRID = '#e4e3de'
set style line 1 lc rgb LU lw 2 pt 7 ps 0.9
set style line 2 lc rgb BI lw 2 pt 5 ps 0.9
set style line 3 lc rgb LU lw 1.2 dt 2 pt 6 ps 0.7
set style line 4 lc rgb LU lw 1.2 dt 3 pt 8 ps 0.7
set style line 5 lc rgb BI lw 1.2 dt 2 pt 4 ps 0.7
set style line 9 lc rgb GRID lw 0.8
set border 3 lc rgb MUTED; set tics nomirror textcolor rgb INK
set grid ytics ls 9 back
set key top left Left reverse noautotitle textcolor rgb INK samplen 2.5 spacing 1.15
set datafile missing 'nan'

do_plot(term_cmd) = 0
set macros
do for [T in "pdf png"] {
  if (T eq "pdf") { set terminal pdfcairo size 10in,4in font "Helvetica,11"; set output out.'.pdf' } \
  else { set terminal pngcairo size 1500,600 font "Helvetica,15"; set output out.'.png' }
  set multiplot layout 1,2 title "m-mode scalar self-force, Schwarzschild, 4 domains (r_0 = 10M, m = 2): wall time for one solve" font ",13"
  set key top left Left reverse noautotitle textcolor rgb INK samplen 2.5 spacing 1.15
  set logscale y; set format y "10^{%L}"
  set xlabel "N  (N_1 = N/2, N_2 = N per domain)"; set ylabel "wall time [s]"
  set xrange [8:82]; set yrange [0.01:10000]
  plot dat u 1:4 w lp ls 1 t "direct LU (method 1): total", \
       dat u 1:5 w lp ls 3 t "   of which spectral Jacobian assembly", \
       dat u 1:6 w lp ls 4 t "   of which dense LU", \
       dat u 1:7 w lp ls 2 t "BiCGStab + FD_6 preconditioner (method 2): total", \
       dat u 1:8 w lp ls 5 t "   of which J_{FD} assembly + RCM + band LU"
  unset logscale y; set format y "%g"
  set ylabel "speed-up  t_{LU} / t_{BiCGStab}"; set xrange [8:42]; set yrange [0:*]
  unset key
  plot dat u 1:11 w lp ls 2, dat u 1:11:(sprintf("%.0f×", $11)) w labels offset 0,1 textcolor rgb INK
  unset multiplot
}
