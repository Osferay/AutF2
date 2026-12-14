gap> F    := FreeGroup( 2 );;
gap> aut  := RandomAutomorphismOfF2( F, 8 );;
gap> imgs := ImageOfBasisByAutomorphismOfF2( aut );;
gap> lcf  := LeftCanonicalFormOfAutomorphismOfF2( F, imgs[1], imgs[2] );;
gap> AutomorphismOfF2ByLCF( F, lcf ) = aut;
true
gap> B   := MatrixRepresentationOfAutomorphismOfF2( aut );;
gap> new := AutomorphismOfF2ByMatrix( F, B );
gap> MatrixRepresentationOfAutomorphismOfF2( new ) = B;
true