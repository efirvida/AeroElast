# T134 addendum 1 (before any number; the tool's tests only)

The skin / web classification rule of README section 0 ("an element with two edges shared by three elements is a one-element-high
web") failed its own test on a synthetic box whose cap is one element wide (the cap was called a web). Replaced, before any real mesh
was read, by: elements are grouped into SHEETS (connected through edges shared by exactly two elements; sheets meet only on junction
edges, i.e. edges shared by three or more elements); a sheet is a WEB when it holds a node that is not a coupling (skin) node, or when
every one of its nodes lies on a junction edge. The hard check is unchanged: the skin cut at every station must be one closed loop.
The test fixture was changed with it (caps two elements wide, webs one element high). Nothing else of the pre-set changes.
