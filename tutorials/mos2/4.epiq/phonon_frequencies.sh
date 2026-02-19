cp ../2.phonons/dynq* .
epiq.x  -inp input_dump > out_dump
cp dynq0 Extr.dynsm0.100000q0
epiq.x  -inp input_wup > out_wup
q2r.x <MoS2.q2r.in > q2r.out
matdyn.x < MoS2.dyn.in > mat.out
epiq.x  -inp input_coold > out_coold

