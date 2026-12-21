# Centralizers of automorphisms of order 2 outside SAut(F2): every returned
# generator commutes with the input, for each of the three classes
# (sigma_1, sigma_3, sigma_3*phi_y) and for conjugates.
gap> F := FreeGroup( "x", "y" );; x := F.1;; y := F.2;;
gap> Commutes := a -> ForAll( CentralizerAutomorphismOfF2( a ), c -> c*a = a*c );;
gap> s1 := AutomorphismOfF2( F, [ "s" ] );;
gap> s3 := AutomorphismOfF2ByImages( F, x, y^-1 );;
gap> s3y := s3*ConjugacyAutomorphismOfF2( F, y );;
gap> g := AutomorphismOfF2( F, [ "s", 2, -1, 3, 3 ] );;
gap> List( [ s1, s3, s3y ], a -> ConjugacyClassFiniteAutomorphismOfF2( a ).id );
[ 1, 3, 4 ]
gap> ForAll( [ s1, s3, s3y, s1^g, s3^g, s3y^g ], Commutes );
true
