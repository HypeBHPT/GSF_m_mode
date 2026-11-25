# Method 2 (BiCGStab + FD preconditioner): Chebyshev transforms vs differentiation matrices for the spectral derivatives
# usage: gnuplot timing_method2.gp   (reads timing_method2_ChebEnhance.dat, made by extract_method2.py)
# columns: 1 N, 2 total (transforms), 3 FD preconditioner (transforms), 4 total (matrices), 5 FD preconditioner (matrices)
OLD = '#eb6834'; NEW = '#2a78d6'; INK = '#3d3d3a'; MUTED = '#8a8a85'; GRID = '#e4e3de'
set style line 1 lc rgb OLD lw 2 pt 7 ps 0.9
set style line 2 lc rgb NEW lw 2 pt 5 ps 0.9
set style line 3 lc rgb OLD lw 1.2 dt 2 pt 6 ps 0.7
set style line 4 lc rgb NEW lw 1.2 dt 2 pt 4 ps 0.7
set style line 5 lc rgb INK lw 1.2 dt 3 pt 0
set style line 9 lc rgb GRID lw 0.8
set border 3 lc rgb MUTED; set tics nomirror textcolor rgb INK
set grid ytics ls 9 back
set datafile missing 'nan'
dat = 'timing_method2_ChebEnhance.dat'
do for [T in "pdf png"] {
  if (T eq "pdf") { set terminal pdfcairo size 10in,4.2in font "Helvetica,11"; set output 'timing_method2_ChebEnhance.pdf' } \
  else { set terminal pngcairo size 1500,630 font "Helvetica,15"; set output 'timing_method2_ChebEnhance.png' }
  set multiplot layout 1,2 title "Method 2 (BiCGStab + FD_6 preconditioner), 4 domains (r_0 = 10M, m = 2): spectral derivatives by transforms vs matrices" font ",13"
  set key top left Left reverse noautotitle textcolor rgb INK samplen 2.5 spacing 1.15
  set logscale y; set format y "10^{%L}"
  set xlabel "N  (N_1 = N/2, N_2 = N per domain)"; set ylabel "wall time [s]"
  set xrange [8:82]; set yrange [0.05:100]
  plot dat u 1:2 w lp ls 1 t "Chebyshev transforms: total", \
       dat u 1:($2-$3) w lp ls 3 t "   of which BiCGStab iterations", \
       dat u 1:4 w lp ls 2 t "differentiation matrices: total", \
       dat u 1:($4-$5) w lp ls 4 t "   of which BiCGStab iterations", \
       dat u 1:5 w l ls 5 t "FD preconditioner build + band LU (unchanged)"
  unset logscale y; set format y "%g"
  set ylabel "speed-up, transforms / matrices"; set yrange [0.6:2.5]
  set key top left
  plot dat u 1:($2/$4) w lp ls 2 t "total", \
       dat u 1:($2/$4):(sprintf("%.2f", $2/$4)) w labels offset 0,-1.1 textcolor rgb INK notitle, \
       dat u 1:(($2-$3)/($4-$5)) w lp ls 4 t "BiCGStab iterations", \
       dat u 1:(($2-$3)/($4-$5)):(sprintf("%.1f", ($2-$3)/($4-$5))) w labels offset 0,1 textcolor rgb INK notitle, \
       1 w l ls 9 notitle
  unset multiplot
}
