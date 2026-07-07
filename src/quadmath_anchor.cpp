extern "C" void force_link_quadmath();
extern "C" void force_link_quadmath() { /* referenced to keep libquadmath in NEEDED */ }
extern "C" void* rootwishart_quadmath_anchor = (void*)&force_link_quadmath;
