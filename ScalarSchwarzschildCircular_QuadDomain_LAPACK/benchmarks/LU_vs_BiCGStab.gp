# usage (from this folder): gnuplot LU_vs_BiCGStab.gp  ->  LU_vs_BiCGStab.pdf, LU_vs_BiCGStab.png
# data: LU_vs_BiCGStab_m{0,2,10}.dat (extract_LU_vs_BiCGStab.py), columns in their headers
out = 'LU_vs_BiCGStab'
C0 = '#2a78d6'; C2 = '#1baf7a'; C10 = '#eb6834'; INK = '#3d3d3a'; MUTED = '#8a8a85'; GRID = '#e4e3de'
f(m) = sprintf('LU_vs_BiCGStab_m%d.dat', m)
set style line 1 lc rgb C0  lw 2 pt 7 ps 0.9
set style line 2 lc rgb C2  lw 2 pt 5 ps 0.9
set style line 3 lc rgb C10 lw 2 pt 9 ps 1.0
set style line 11 lc rgb C0  lw 1.5 dt 2 pt 6 ps 0.9
set style line 12 lc rgb C2  lw 1.5 dt 2 pt 4 ps 0.9
set style line 13 lc rgb C10 lw 1.5 dt 2 pt 8 ps 1.0
set style line 6 lc rgb INK lw 1.0 dt 3 pt 0
set style line 9 lc rgb GRID lw 0.8
set border 3 lc rgb MUTED; set tics nomirror textcolor rgb INK
set grid ytics ls 9 back
set datafile missing 'nan'
set xlabel "N  (N_1 = N/2, N_2 = N)"
set xrange [8:68]
do for [T in "pdf png"] {
  if (T eq "pdf") { set terminal pdfcairo size 11in,8in font "Helvetica,11"; set output out.'.pdf' } \
  else { set terminal pngcairo size 1650,1200 font "Helvetica,15"; set output out.'.png' }
  set multiplot layout 2,2 title "Scalar field, Schwarzschild, 4 domains (r_0 = 10M), puncture + effective source: direct LU vs BiCGStab + FD_6 (LAPACK band LU)" font ",13"

  set logscale y; set format y "10^{%L}"
  set title "Solve time (wall)" textcolor rgb INK
  set ylabel "time [s]"; set yrange [0.01:1000]
  set key top left Left reverse noautotitle textcolor rgb INK samplen 2.5 spacing 1.1
  plot f(0)  u 1:2 w lp ls 11 t "LU, m = 0",  f(2) u 1:2 w lp ls 12 t "LU, m = 2",  f(10) u 1:2 w lp ls 13 t "LU, m = 10", \
       f(0)  u 1:4 w lp ls 1  t "BiCGStab, m = 0", f(2) u 1:4 w lp ls 2 t "BiCGStab, m = 2", f(10) u 1:4 w lp ls 3 t "BiCGStab, m = 10"

  set title "Peak memory"
  set ylabel "peak RSS [MB]"; set yrange [5:5000]
  plot f(0)  u 1:3 w lp ls 11 t "LU, m = 0",  f(2) u 1:3 w lp ls 12 t "LU, m = 2",  f(10) u 1:3 w lp ls 13 t "LU, m = 10", \
       f(0)  u 1:5 w lp ls 1  t "BiCGStab, m = 0", f(2) u 1:5 w lp ls 2 t "BiCGStab, m = 2", f(10) u 1:5 w lp ls 3 t "BiCGStab, m = 10"

  unset logscale y; set format y "%g"
  set title "BiCGStab steps"
  set ylabel "steps"; set yrange [0:*]
  plot f(0) u 1:6 w lp ls 1 t "max per Newton step, m = 0", f(2) u 1:6 w lp ls 2 t "m = 2", f(10) u 1:6 w lp ls 3 t "m = 10", \
       f(0) u 1:7 w lp ls 11 t "total, m = 0", f(2) u 1:7 w lp ls 12 t "m = 2", f(10) u 1:7 w lp ls 13 t "m = 10"

  set logscale y; set format y "10^{%L}"
  set title "Convergence: |Q(N)/Q(N = 64) - 1|,  Q = F^t_m (m = 2, 10), {/Symbol y}(scri, y = 0) (m = 0)"
  set ylabel "relative difference"; set yrange [1e-11:1e3]
  set key top right Right noreverse
  plot f(0)  u 1:9 w lp ls 1  t "BiCGStab, m = 0", f(2) u 1:9 w lp ls 2 t "BiCGStab, m = 2", f(10) u 1:9 w lp ls 3 t "BiCGStab, m = 10", \
       f(0)  u 1:8 w p ls 11 t "LU, m = 0", f(2) u 1:8 w p ls 12 t "LU, m = 2", f(10) u 1:8 w p ls 13 t "LU, m = 10"
  unset multiplot
}
