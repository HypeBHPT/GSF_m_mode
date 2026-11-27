# usage (from this folder): gnuplot step4_scaling.gp  ->  step4_scaling.pdf, step4_scaling.png
# data: step4_scaling.dat (extracted from step4_scaling.log), columns described in its header
# Timing: "solve" = time of solve_equations. LAPACK runs: wall clock (omp_get_wtime, rerun after commit c51d95d).
# NR and dense LU runs: clock() (one thread, CPU ~ wall). The preconditioner timers (J_FD assembly, band LU,
# solves) are wall clock in all runs.
dat = 'step4_scaling.dat'; out = 'step4_scaling'
LU = '#eb6834'; NR = '#1baf7a'; LA = '#2a78d6'; INK = '#3d3d3a'; MUTED = '#8a8a85'; GRID = '#e4e3de'
set style line 1 lc rgb LU lw 2 pt 7 ps 0.9
set style line 2 lc rgb NR lw 2 pt 9 ps 1.0
set style line 3 lc rgb LA lw 2 pt 5 ps 0.9
set style line 4 lc rgb LA lw 1.2 dt 2 pt 4 ps 0.8
set style line 5 lc rgb NR lw 1.2 dt 2 pt 8 ps 0.8
set style line 6 lc rgb INK lw 1.0 dt 3 pt 0
set style line 9 lc rgb GRID lw 0.8
set border 3 lc rgb MUTED; set tics nomirror textcolor rgb INK
set grid ytics ls 9 back
set datafile missing 'nan'
set key top left Left reverse noautotitle textcolor rgb INK samplen 2.5 spacing 1.1
set xlabel "N  (N_1 = N_2 = N in all domains)"
set xrange [8:84]
do for [T in "pdf png"] {
  if (T eq "pdf") { set terminal pdfcairo size 13in,7.6in font "Helvetica,11"; set output out.'.pdf' } \
  else { set terminal pngcairo size 1950,1140 font "Helvetica,15"; set output out.'.png' }
  set multiplot layout 2,3 title "Teukolsky s = -2, Kerr a = 0.6M, 4 domains (r_0 = 10M, m = 2), test function: one solve" font ",13"

  set logscale y; set format y "10^{%L}"
  set ylabel "time [s]"; set yrange [0.1:3000]
  set title "Solve time" textcolor rgb INK
  set key bottom right Right noreverse
  plot dat u 1:19 w lp ls 1 t "direct LU (dense)", \
       dat u 1:11 w lp ls 2 t "BiCGStab + FD_6, NR band LU", \
       dat u 1:2  w lp ls 3 t "BiCGStab + FD_6, LAPACK band LU", \
       dat u 1:($7+$8+$9) w lp ls 4 t "LAPACK: preconditioner part", \
       dat u 1:(4.9e-5*$1**3.75) w l ls 6 t "N^{3.75}"

  set title "Preconditioner (wall time)"
  set ylabel "time [s]"; set yrange [0.01:500]
  plot dat u 1:8  w lp ls 3 t "band LU, LAPACK", \
       dat u 1:17 w lp ls 2 t "band LU, NR", \
       dat u 1:9  w lp ls 4 t "PC solves, LAPACK", \
       dat u 1:18 w lp ls 5 t "PC solves, NR", \
       dat u 1:7  w l  ls 6 t "J_FD assembly + RCM"

  set title "Peak memory"
  set ylabel "peak RSS [MB]"; set yrange [20:20000]
  plot dat u 1:20 w lp ls 1 t "direct LU (dense)", \
       dat u 1:3  w lp ls 3 t "BiCGStab, LAPACK", \
       dat u 1:12 w lp ls 2 t "BiCGStab, NR", \
       dat u 1:(0.025*$1**2.85) w l ls 6 t "N^{2.85}"

  unset logscale y; set format y "%g"
  set title "BiCGStab steps"
  set key top left Left reverse
  set ylabel "steps"; set yrange [0:500]
  plot dat u 1:4  w lp ls 3 t "total, LAPACK", \
       dat u 1:13 w lp ls 2 t "total, NR", \
       dat u 1:5  w lp ls 4 t "max per Newton step, LAPACK", \
       dat u 1:14 w lp ls 5 t "max per Newton step, NR"

  set title "Band width after RCM"
  set ylabel "m_1 = m_2"; set yrange [0:2800]
  plot dat u 1:10 w lp ls 3 t "band (RCM)", \
       dat u 1:(32*$1+22) w l ls 6 t "32 N + 22"

  set logscale y; set format y "10^{%L}"
  set title "Error vs test function"
  set ylabel "max |error| (all domains, fields)"; set yrange [1e-12:1e-3]
  set key top right Right noreverse
  plot dat u 1:6  w lp ls 3 t "BiCGStab, LAPACK", \
       dat u 1:15 w lp ls 5 t "BiCGStab, NR", \
       dat u 1:21 w p  ls 1 t "direct LU"
  unset multiplot
}
