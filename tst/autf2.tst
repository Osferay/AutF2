gap> F := FreeGroup( 2 );;
gap> phi1 := AutomorphismOfF2( F, [F.1*F.2^-1, F.2] );;
gap> phi2 := AutomorphismOfF2( F, [F.1, F.2*F.1] );;
gap> phi3 := AutomorphismOfF2( F, [F.2^-1*F.1, F.2] );;
gap> sigma := AutomorphismOfF2( F, [F.2, F.1] );;
gap> IsIdentityAutomorphismOfF2( Inverse( phi1 )*Inverse( phi3 )*phi1*phi3 );
true
gap> IsIdentityAutomorphismOfF2( Inverse( phi3 )*Inverse( phi2 )*Inverse(phi3)*phi2*phi3*phi2 );
true
gap> IsIdentityAutomorphismOfF2( Inverse( phi2 )*Inverse( phi1 )*Inverse( phi2 )*phi1*phi2*phi1 );
true
gap> IsIdentityAutomorphismOfF2( (phi1*phi2*phi3 )^4 );
true
gap> IsIdentityAutomorphismOfF2( phi1^sigma*phi2 );
true
gap> IsIdentityAutomorphismOfF2( Inverse( phi3 )*Inverse( phi2 )*phi1*phi2*phi3*(phi3^sigma) );
true
gap> Order( sigma );
2
gap> aut := AutomorphismOfF2( F, [F.1^-1*F.2^-1*F.1*F.2*F.1, F.1^-1*F.2*F.1 ] );;
gap> ConjugacyElementInnerAutomorphismOfF2( aut );
f2*f1
gap> phi4 := phi3^-1*phi2^-1*phi1^-1*phi2*phi3;;
gap> ImageByAutomorphismOfF2( phi1*phi3*phi4, F.1*F.2 );
f2^-1*f1^2