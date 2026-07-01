"""
certcut -- protected-terminal minimum vertex-cut toolkit.

Reusable functions behind the manuscript "Blocking the Disease Axis:
Protected-Terminal Vertex Cuts for Control-Point Discovery in Severe COVID-19".

Public API
----------
graph_building     load the interactome / endpoints, extract the giant component
vertex_cut         node-splitting + max-flow -> minimum protected-terminal cut
cut_enumeration    enumerate ALL minimum cuts (Picard-Queyranne) + membership freq
menger_certificate extract the vertex-disjoint initiator->effector paths
null_models        degree-matched and terminal-distance permutation nulls
endpoint_sensitivity  leave-one-terminal-out, endpoint variants, negative controls
benchmarking       competing network methods + matched-budget recovery scoring
plotting           figure helpers (forest plot, degree vs. |Welch t| scatter)

The novelty of the study is the *formulation* (a protected-terminal minimum
vertex cut on a pre-specified disease axis, certified by Menger's theorem), not
the max-flow algorithm itself, which is classical (node splitting + preflow-push).
"""
__version__ = "1.0.0"
