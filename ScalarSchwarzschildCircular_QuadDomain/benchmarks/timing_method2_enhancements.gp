# Method 2 (BiCGStab + FD preconditioner): wall time for successive code optimisations.
# usage: gnuplot timing_method2_enhancements.gp   (reads timing_method2_enhancements.dat, made by extract_method2_enhancements.py)
# columns: 1 N, then (total, pc) per version: version i -> total in column 2i, FD preconditioner in column 2i+1
# versions (add a label and a colour when a new version is appended to the .dat file):
array label[4] = ["Chebyshev transforms (79f1cfe)", "differentiation matrices (ac0c8e7)", "+ background derivatives once per BiCGStab (ec7f1e0)", "+ parameters passed by pointer"]
array color[5] = ["#eb6834", "#2a78d6", "#1baf7a", "#eda100", "#e87ba4"]
array point[5] = [7, 5, 9, 11, 13]
nv = |label|
INK = '#3d3d3a'; MUTED = '#8a8a85'; GRID = '#e4e3de'
set style line 9 lc rgb GRID lw 0.8
set border 3 lc rgb MUTED; set tics nomirror textcolor rgb INK
set grid ytics ls 9 back
set datafile missing 'nan'
dat = 'timing_method2_enhancements.dat'
do for [T in "pdf png"] {
  if (T eq "pdf") { set terminal pdfcairo size 10in,4.2in font "Helvetica,11"; set output 'timing_method2_enhancements.pdf' } \
  else { set terminal pngcairo size 1500,630 font "Helvetica,15"; set output 'timing_method2_enhancements.png' }
  set multiplot layout 1,2 title "Method 2 (BiCGStab + FD_6 preconditioner), 4 domains (r_0 = 10M, m = 2): code optimisations" font ",13"
  set key top left Left reverse noautotitle textcolor rgb INK samplen 2.5 spacing 1.15
  set logscale y; set format y "10^{%L}"
  set xlabel "N  (N_1 = N/2, N_2 = N per domain)"; set ylabel "wall time [s]  (min of 3 runs)"
  set xrange [8:82]; set yrange [0.05:100]
  plot for [i=1:nv] dat u 1:(column(2*i)) w lp lc rgb color[i] lw 2 pt point[i] ps 0.9 t label[i], \
       dat u 1:(column(2*nv+1)) w l lc rgb INK lw 1.2 dt 3 t "FD preconditioner build + band LU (latest)"
  unset logscale y; set format y "%g"
  set ylabel "speed-up relative to Chebyshev transforms"; set yrange [0:2.6]
  set key bottom right
  plot for [i=2:nv] dat u 1:($2/column(2*i)) w lp lc rgb color[i] lw 2 pt point[i] ps 0.9 t label[i], \
       dat u 1:($2/column(2*nv)):(sprintf("%.2f", $2/column(2*nv))) w labels offset 0,1 textcolor rgb INK notitle, \
       1 w l ls 9 notitle
  unset multiplot
}
