# ==============================================================================
# PyMOL Publication Ray-Trace Script (Alternative to ChimeraX)
# Usage: Open PyMOL -> File -> Run Script -> select 04_pymol_hero_render.pml
# ==============================================================================

reinitialize
bg_color white
load ../structures/rfd_bb49_seq1.pdb, complex1

# Clean cartoon + translucent target surface
hide everything
show cartoon, complex1
set cartoon_fancy_helices, 1
set cartoon_smooth_loops, 1

# Target PD-L1 (Chain A)
color gray85, chain A
create target_surf, chain A
show surface, target_surf
color gray90, target_surf
set transparency, 0.35, target_surf

# Hotspots Ile54, Tyr56, Met115
select hotspots, chain A and resi 54+56+115
show sticks, hotspots
color tv_red, hotspots
set stick_radius, 0.22, hotspots

# Binder (Chain B)
color marine, chain B
set cartoon_oval_length, 1.35, chain B

# Interface polar contacts
dist iface_hbonds, chain A, chain B, mode=2, cutoff=3.5
hide labels, iface_hbonds
color brightorange, iface_hbonds
set dash_width, 2.5

# Publication ray-tracing settings
set ray_trace_mode, 1
set ray_shadows, 1
set ambient, 0.42
set spec_reflect, 0.35
set antialias, 2
set ray_opaque_background, 0

orient complex1
turn y, -25
turn x, 12
zoom complex1, 2
ray 2400, 1800
png ../pymol_hero_rfd_bb49_seq1_4K.png, dpi=300
