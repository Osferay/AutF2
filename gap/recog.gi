WhiteheadAutomorphismsOfF2 := function( F )
    local gens, igens, type1, type2, typec, sigma1, sigma2;

	type2    := [];
	gens     := GeneratorsOfGroupOfAutomorphismsOfF2( F );
	igens    := InverseOfGeneratorsOfGroupOfAutomorphismsOfF2( F );
    type2[1] := rec( map := ShallowCopy( gens[2] ), word := [1] );
    type2[2] := rec( map := ShallowCopy( gens[3] ), word := [2] );
    type2[3] := rec( map := ShallowCopy( gens[4] ), word := [3] );
    type2[4] := rec( map := (gens[2]^-1)^(gens[3]*gens[4]), word := [-3,-2,-1,2,3] );
    type2[5] := rec( map := ShallowCopy( igens[1] ), word := [-1] );
    type2[6] := rec( map := ShallowCopy( igens[2] ), word := [-2] );
    type2[7] := rec( map := ShallowCopy( igens[3] ), word := [-3] );
    type2[8] := rec( map := (gens[2])^(gens[3]*gens[4]), word := [-3,-2,1,2,3] );

    type1   := [];
    sigma2  := ShallowCopy( gens[1] );
    sigma1  := gens[2]*gens[3]*gens[4];
    Add( type1, rec( map := sigma1, word := [1,2,3] ) );
    Add( type1, rec( map := sigma1^2, word := [1,2,1,3,2,3] ) );
    Add( type1, rec( map := sigma1^3, word := [ "d", 2, 3, 2 ] ) );
    Add( type1, rec( map := sigma2, word := ["s"] ) );
    Add( type1, rec( map := sigma1*sigma2, word := [ "s", "d", 2, 3, 2 ] ) );
    Add( type1, rec( map := sigma1^2*sigma2, word := [ "s", 1, 2, 1, 3, 2, 3 ] ) );
    Add( type1, rec( map := sigma1^3*sigma2, word := [ "s", 1, 2, 3 ] ) );

	typec   := [];
	Add( typec, rec( map := ConjugatorAutomorphism( F, F.2 ), word := [ "d", 1, 2, 1, 3, 2, 3 ] ) );
	Add( typec, rec( map := ConjugatorAutomorphism( F, F.1 ), word := [ "d", 2, 3, 2, 2, 3, 2 ] ) );
	Add( typec, rec( map := ConjugatorAutomorphism( F, F.2^-1 ), word := [ "d", 2, 1, 3, 2, 1, 1 ] ) );
	Add( typec, rec( map := ConjugatorAutomorphism( F, F.1^-1 ), word := [ "d", 3, 2, 1, 1, 2, 3 ] ) );

    return rec( type1 := type1, type2 := type2, typec := typec, all := Concatenation( type1, type2, typec ) );

end;

WhiteheadReductionAlgorithm := function( F, w )
    local WhiteheadLengthReduction, W, u, aut, word;

	WhiteheadLengthReduction := function( W, w )
		local i, img;

		for i in [1..Length(W)] do
			img := ImageElm( W[i].map, w );
			if Length( img ) < Length(w) then
				return rec( aut := W[i], img := img, );
			fi;
		od;

		return false;
	end;

    W    := WhiteheadAutomorphismsOfF2( F ).type2;
    u    := ShallowCopy( w );
	word := [];
    aut  := IdentityMapping( F );
    u    := WhiteheadLengthReduction( W, u );

    while not IsBool(u) do
		word :=Concatenation( word, u.aut.word );
        aut  := aut * u.aut.map;
        u    := u.img;
        u    := WhiteheadLengthReduction( W, u );
    od;

    return rec( aut := aut, min := ImageElm( aut, w ), word := word );

end;

InstallMethod( AreAutomorphicEquivalent,
	"For a free group and two elements",
	[ IsFreeGroup, IsAssocWordWithInverse, IsAssocWordWithInverse ],
	function( F, u, v )
		local red1, red2, W, ae, conj, w, word;

		if u = v then
			return rec( map := IdentityMapping( F ), word := [] );
		fi;

		if IsCyclicallyReducedWord( u ) and IsCyclicallyReducedWord(v) then
			red1 := WhiteheadReductionAlgorithm( F, u );
			red2 := WhiteheadReductionAlgorithm( F, v );

			if Length( red1.min ) = Length( red2.min ) then
				W := WhiteheadAutomorphismsOfF2( F ).type1;

				for w in W do
					if ImageElm( w.map, red1.min ) = red2.min then
						word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( red1.word, w.word ) );
						word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( word, InverseWordOfAutomorphismOfF2( red2.word ) ) );
						return rec( map := red1.aut*w.map*red2.aut^-1, word := word );
					fi;
				od;

				return false;
			else 
				return false;
			fi;

		else
			red1 := CyclicallyReducedWord( u );
			red2 := CyclicallyReducedWord( v );

			ae   := AreAutomorphicEquivalent( F, red1, red2 );

			if IsBool(ae) then
				return false;
			fi;

			conj := RepresentativeAction( F, ImageElm( ae.map, u ), v );
			if IsBool( conj ) then
				return false;
			fi;

			conj := ConjugatorAutomorphism( F, conj );
			word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( ae.word, WordOfAutomorphismInnerAutomorphismOfF2( conj ) ) );
			return rec( map := ae.map*conj, word := word );
		fi;
end );

InstallMethod( LeftCanonicalFormOfAutomorphismOfF2,
    "for a free group and two elements",
    [ IsAutomorphismOfF2 ],
	function( aut )
		local reduce, word, gens, imgs, ae, W, r, F;

		reduce := function( W, aut, w )
			local	a, img;

			img := ImageElm( aut, w );
			for a in W{[2..Length(W)]} do 
				if Length( ImageElm( a.map, img ) ) < Length( img ) then
					return a;
				fi;
			od;
			return false;
		end;

		if IsInnerAutomorphismOfF2( aut ) then
			word := WordOfAutomorphismInnerAutomorphismOfF2( aut );
			return LeftCanonicalFormWordOfAutomorphismOfF2( word );
		fi;

		F    := aut!.source;
		gens := GeneratorsOfGroup( F );
		imgs := ImageOfBasisByAutomorphismOfF2( aut );
		ae   := AreAutomorphicEquivalent( F, gens[1], imgs[1] );
		word := ae.word;


		ae   := Inverse( ae.map );
		word := InverseWordOfAutomorphismOfF2( word );
		W    := WhiteheadAutomorphismsOfF2( F ).all{[7,9,11,13,15,17,19]};
		r    := rec( map := IdentityMapping( aut!.source), word := [] );
		
		while not IsBool( r ) do
			ae   := ae*r.map;
			word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( word, r.word ) );

			if ImageElm( ae, imgs[2] ) = gens[2] then
				return InverseWordOfAutomorphismOfF2( word );
			elif ImageElm( ae, imgs[2] ) = gens[2]^-1 then
				word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( word, W[1].word ) );
				return InverseWordOfAutomorphismOfF2( word );
			fi;
			r := reduce( W, ae, imgs[2] );
		od;

end );

InstallMethod( AutomorphismOfF2ByMatrix,
    "for a free group and a matrix",
    [ IsFreeGroup, IsList ],
    function( F, M )

		local w, word, t, s, v, i;

		w    := WordGL2ZinSU( M );
		word := [];
		t    := ["d", 1, 2, 3, 2, 1, 1, 2, 3];
		s    := [1, 2, 3];

		if w.e = 1 then
			word := ["s"];
		fi;

		for i in [1..(w.s)] do
			word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( word, s ) );
		od;

		for v in w.w do
			if v = 1 then 
        		word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( word, s ) );
			else
				word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( word, t ) );
			fi;
    	od;
		
		word := LeftCanonicalFormWordOfAutomorphismOfF2( word );

		return AutomorphismOfF2ByLCF( F, word );
end );