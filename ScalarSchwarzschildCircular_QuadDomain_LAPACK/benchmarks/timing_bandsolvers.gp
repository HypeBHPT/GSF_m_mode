# Method 2 (BiCGStab + FD preconditioner): band solver of the FD preconditioner.
# usage: gnuplot timing_bandsolvers.gp   (reads timing_bandsolvers.dat, made by extract_bandsolvers.py)
# columns: 1 N, 2 n, 3 bandwidth; version i: total 5i-1, assembly 5i, band LU 5i+1, solves 5i+2, number of solves 5i+3
array label[3] = ["Numerical Recipes bandec/banbks (QuadDomain, bbb783e)", "LAPACK dgbtrf/dgbtrs, Accelerate (default threads)", "LAPACK dgbtrf/dgbtrs, Accelerate (1 thread)"]
array color[5] = ["#eb6834", "#2a78d6", "#1baf7a", "#eda100", "#e87ba4"]
array point[5] = [7, 5, 9, 11, 13]
nv = |label|
INK = '#3d3d3a'; MUTED = '#8a8a85'; GRID = '#e4e3de'
set style line 9 lc rgb GRID lw 0.8
set border 3 lc rgb MUTED; set tics nomirror textcolor rgb INK
set grid ytics ls 9 back
set datafile missing 'nan'
dat = 'timing_bandsolvers.dat'
do for [T in "pdf png"] {
  if (T eq "pdf") { set terminal pdfcairo size 10in,4.2in font "Helvetica,11"; set output 'timing_bandsolvers.pdf' } \
  else { set terminal pngcairo size 1500,630 font "Helvetica,15"; set output 'timing_bandsolvers.png' }
  set multiplot layout 1,2 title "Method 2 (BiCGStab + FD_6 preconditioner), 4 domains (r_0 = 10M, m = 2): band solver of the FD preconditioner (Apple M2 Max)" font ",13"
  set key top left Left reverse noautotitle textcolor rgb INK samplen 2.5 spacing 1.15
  set logscale y; set format y "10^{%L}"
  set xlabel "N  (N_1 = N/2, N_2 = N per domain)"; set ylabel "wall time [s]  (min of 3 runs)"
  set xrange [8:82]; set yrange [0.05:100]
  plot for [i=1:nv] dat u 1:(column(5*i-1)) w lp lc rgb color[i] lw 2 pt point[i] ps 0.9 t label[i], \
       dat u 1:(column(5)) w l lc rgb INK lw 1.2 dt 3 t "J_{FD} assembly + RCM (all versions)"
  set ylabel "time in the band solver [s]"; set yrange [0.0005:20]
  set key top left
  plot for [i=1:nv] dat u 1:(column(5*i+1)) w lp lc rgb color[i] lw 2 pt point[i] ps 0.9 t (i==1 ? "band LU factorisation (solid)" : ""), \
       for [i=1:nv] dat u 1:(column(5*i+2)) w lp lc rgb color[i] lw 1.2 dt 2 pt point[i] ps 0.7 t (i==1 ? "preconditioner solves, all BiCGStab steps (dashed)" : "")
  unset multiplot
}
