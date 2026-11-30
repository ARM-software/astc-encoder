Missing change	Current branch

Smaller-table specialization	Lacks explicit 16-entry paths and single-plane dispatch between 16/32/64-entry tables for scoring and refitting. Current lookups do use a count hint.

ISA improvements	Lacks NEON hardware dot products, AVX-512 VNNI dot products, and AVX-512 table preparation using 128-bit loads to match quantizer stores. These also include build/runtime ISA checks.

SSE2 float fallback	The older branch retains float interpolation for scoring/refitting on SSE2; this branch always uses integer interpolation.
