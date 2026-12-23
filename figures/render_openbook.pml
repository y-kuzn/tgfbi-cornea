
reinitialize
load 5NV6.cif, raw
hide everything
create d4, raw and polymer and chain A and resi 502-632
create d3, raw and polymer and chain A and resi 375-501
delete raw
/print("ATOMS d4=%d d3=%d" % (cmd.count_atoms("d4"), cmd.count_atoms("d3")))

bg_color white
set ray_opaque_background, 1
set ray_shadows, 0
set antialias, 2
set depth_cue, 0
set ray_trace_fog, 0
set surface_quality, 1
set field_of_view, 20.0

set_color d4_c,   [0.788, 0.851, 0.902]
set_color d3_c,   [0.910, 0.894, 0.867]
set_color foot4,  [0.498, 0.616, 0.702]
set_color foot3,  [0.608, 0.545, 0.451]
set_color int_c,  [0.075, 0.314, 0.357]
set_color mot_c,  [0.482, 0.247, 0.616]
set_color amy_c,  [0.106, 0.424, 0.659]

show surface, d4
color d4_c, d4
color foot4, d4 and resi 502+577+578+579+580+581+582+604
color int_c, d4 and resi 615-619
color mot_c, d4 and resi 620-624

show surface, d3
color d3_c, d3
color foot3, d3 and resi 430+464+466+468+471+473+475+476+478+499+500
color amy_c, d3 and resi 496+501

enable d4
disable d3
set_view (\
      0.11433,  -0.76209,  -0.63730,\
      0.04978,   0.64510,  -0.76248,\
      0.99219,   0.05545,   0.11169,\
      0.00000,   0.00000,-150.00000,\
    109.32994, 43.82897, -7.64558,\
    120.00000, 180.00000,  -20.00000 )
/print("panel b visible objects: %s" % cmd.get_names("objects", enabled_only=1))
png interface_fas14.png, width=1600, height=1600, dpi=300, ray=1

enable d3
disable d4
set_view (\
     -0.11433,  -0.76209,   0.63730,\
     -0.04978,   0.64510,   0.76248,\
     -0.99219,   0.05545,  -0.11169,\
      0.00000,   0.00000,-150.00000,\
     90.33283, 21.10042, -4.31624,\
    120.00000, 180.00000,  -20.00000 )
/print("panel c visible objects: %s" % cmd.get_names("objects", enabled_only=1))
png interface_fas13.png, width=1600, height=1600, dpi=300, ray=1
/print("DONE")
