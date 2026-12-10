# Every generator returned by CentralizerAutomorphismOfF2 commutes with the
# input; for special automorphisms the element outside SAut(F2) used to be
# sigma*c instead of sigma*c^-1.
gap> F := FreeGroup( "x", "y" );; x := F.1;; y := F.2;;
gap> Commutes := a -> ForAll( CentralizerAutomorphismOfF2( a ), c -> c*a = a*c );;
gap> ForAll( [ x, x*y, x^2, Comm( x, y ) ], w -> Commutes( ConjugacyAutomorphismOfF2( F, w ) ) );
true
gap> Commutes( AutomorphismOfF2ByImages( F, x, x*y ) );
true
gap> ForAny( CentralizerAutomorphismOfF2( ConjugacyAutomorphismOfF2( F, x ) ), c -> not IsSpecialAutomorphismOfF2( c ) );
true
