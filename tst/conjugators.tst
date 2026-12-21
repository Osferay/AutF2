# The element returned by AreConjugateAutomorphismsOfF2( a, b ) conjugates
# a to b.
gap> F := FreeGroup( "x", "y" );; x := F.1;; y := F.2;;
gap> IsConj := function( a, b ) local c; c := AreConjugateAutomorphismsOfF2( a, b ); return not IsBool( c ) and a^c = b; end;;
gap> sigma := AutomorphismOfF2( F, [ "s" ] );;
gap> phi := AutomorphismOfF2ByImages( F, x, x*y );;

# special automorphisms conjugate only by an element outside SAut(F2)
gap> IsConj( phi, phi^sigma );
true
gap> ForAll( [ [ 1 ], [ 2 ], [ 3, 2 ], [ 3, 3 ] ], w -> IsConj( AutomorphismOfF2( F, w ), AutomorphismOfF2( F, w )^sigma ) );
true
gap> IsConj( ConjugacyAutomorphismOfF2( F, Comm( x, y ) ), ConjugacyAutomorphismOfF2( F, Comm( y, x ) ) );
true

# automorphisms of order 2
gap> a := AutomorphismOfF2( F, [ "s", "d", 1, 2, 3, 2, 1, 1, 2, 3, 3 ] );;
gap> Order( a );
2
gap> IsConj( a, a^AutomorphismOfF2( F, [ 1, 3, 1 ] ) );
true
gap> IsConj( sigma, sigma^AutomorphismOfF2( F, [ 2, -1, 3, 3 ] ) );
true
