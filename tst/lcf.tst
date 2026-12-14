gap> F    := FreeGroup(2);
gap> phi1 := AutomorphismOfF2ByLCF( F, [1] );
Automorphism of F2 with image [ f1*f2^-1, f2 ]
gap> phi2 := AutomorphismOfF2ByLCF( F, [2] );
Automorphism of F2 with image [ f1, f2*f1 ]
gap> phi3 := AutomorphismOfF2ByLCF( F, [3] );
Automorphism of F2 with image [ f2^-1*f1, f2 ]
gap> AutomorphismOfF2ByLCF( F, ["s"] );
Automorphism of F2 with image [ f2, f1 ]
gap> LeftCanonicalFormWordOfAutomorphismOfF2( [1,2,1,3,2,1] );
[ "d" ]
gap> AutomorphismOfF2ByLCF( F, ["d"] );
Automorphism of F2 with image [ f2*f1^-1*f2^-1, f2^-1 ]
gap> phi4 := phi3^-1*phi2^-1*phi1^-1*phi2*phi3;;
gap> cent := CentralizerSpecialAutomorphismOfF2( phi4 );;
gap> ForAll( cent, x -> phi4*x = x*phi4 );
true