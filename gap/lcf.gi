GeneratorsOfGroupOfAutomorphismsOfF2 := function( F )
	local	gens, sigma, delta,
			phi1, phi2, phi3;

	gens  := GeneratorsOfGroup( F );

	sigma := [F.2, F.1];
    sigma := GroupHomomorphismByImagesNC( F, F, gens, sigma );

	phi1  := [F.1*F.2^-1, F.2];
    phi1  := GroupHomomorphismByImagesNC( F, F, gens, phi1 );

	phi2  := [F.1, F.2*F.1];
    phi2  := GroupHomomorphismByImagesNC( F, F, gens, phi2 );

	phi3  := [F.2^-1*F.1, F.2];
    phi3  := GroupHomomorphismByImagesNC( F, F, gens, phi3 );

	delta := [F.2*F.1^-1*F.2^-1, F.2^-1];
    delta := GroupHomomorphismByImagesNC( F, F, gens, delta );

	return [ sigma, phi1, phi2, phi3, delta ];
end;

InverseOfGeneratorsOfGroupOfAutomorphismsOfF2 := function( F )
	local	gens, iphi1, iphi2, iphi3;

	gens  := GeneratorsOfGroup( F );

	iphi1  := [F.1*F.2, F.2];
    iphi1  := GroupHomomorphismByImagesNC( F, F, gens, iphi1 );

	iphi2  := [F.1, F.2*F.1^-1];
    iphi2  := GroupHomomorphismByImagesNC( F, F, gens, iphi2 );

	iphi3  := [F.2*F.1, F.2];
    iphi3  := GroupHomomorphismByImagesNC( F, F, gens, iphi3 );

	return [ iphi1, iphi2, iphi3 ];
end;

ReduceWordOfAutomorphismOfF2 := function( word )
	local	red, i;

	red := ShallowCopy( word );

	for i in [1..Length( red )-1] do
		if IsInt( red[i] ) and IsInt( red[ i+1 ] ) then
			if red[i] = -red[i+1] then
				Remove( red, i+1 ); Remove( red, i );
				return ReduceWordOfAutomorphismOfF2( red );
			fi;
		elif red[i] = "s" and red[i+1] = "s" then
			Remove( red, i+1 ); Remove( red, i );
			return ReduceWordOfAutomorphismOfF2( red );
		elif red[i] = "d" and red[i+1] = "d" then
			Remove( red, i+1 ); Remove( red, i );
			return ReduceWordOfAutomorphismOfF2( red );
		fi;
	od;

	return red;
end;

WordOfSpecialAutomorphismOfF2ToBraidWord := function( word )
	local braid, i;

	braid := ShallowCopy( word );

	for i in [1..Length( braid )] do

		if braid[i] = "d" then
			braid[i] := 4;
		fi;
	
	od;
	
	return braid;
end;

BraidWordToWordOfSpecialAutomorphismOfF2 := function( braid )
	local word, i;

	word := ShallowCopy( braid );
	if word[1] = 0 then
		return [];
	fi;

	if word[1] = 4 then
		word[1] := "d";
	fi;
	
	return word;
end;

LeftCanonicalFormWordOfAutomorphismOfF2 := function( word ) 
    local MoveSigmaToLeft, lcf, spe;

    MoveSigmaToLeft := function( word )
        local	pos, mov, tmp;

        mov := ReduceWordOfAutomorphismOfF2( word );
        pos := Positions( mov, "s" );

        if pos <> [1] and not IsEmpty( pos ) then 
            pos := Last( pos );
            if mov[ pos-1 ] = "d" then
                tmp := mov{[1..pos-2]};
                Append( tmp, [ "s", 1, 2, 1, 1, 2, 3] );
                Append( tmp, mov{ [pos+1..Length(mov) ] } );
                mov := ShallowCopy( tmp );
            elif AbsInt( mov[ pos-1 ] ) = 1 then
                mov[ pos ] := -1*SignInt( mov[ pos-1 ] )*2;
                mov[ pos-1 ] := "s";
            elif AbsInt( mov[ pos-1 ] ) = 2 then
                mov[ pos ] := -1*SignInt( mov[ pos-1 ] )*1;
                mov[ pos-1 ] := "s";
            elif AbsInt( mov[ pos-1 ] ) = 3 then
                tmp := mov{[1..pos-2]};
                Append( tmp, [ "s", -3, -2, -1*SignInt( mov[ pos-1 ] )*1, 2, 3] );
                Append( tmp, mov{ [pos+1..Length(mov) ] } );
                mov := ShallowCopy( tmp );
            fi;
            
            mov := ReduceWordOfAutomorphismOfF2( mov );
            return MoveSigmaToLeft( mov );
        fi;

        return mov;
    end;

	if IsEmpty( word ) then
		return [];
	fi;

	lcf := ShallowCopy( word );
    lcf := MoveSigmaToLeft( lcf );
	spe := true;

    if lcf[1] = "s" then
		lcf := lcf{[2..Length(lcf)]};
		spe := false;
	fi;

	lcf := WordOfSpecialAutomorphismOfF2ToBraidWord( lcf );

	AutF2WriteJSON( lcf );
	AutF2CallCpp( "lcf" );
	lcf := AutF2ReadJSON();
	
	lcf := BraidWordToWordOfSpecialAutomorphismOfF2( lcf );
	
	if not spe then
		Add( lcf, "s", 1 );
	fi;

	return lcf;

end;

InverseWordOfAutomorphismOfF2 := function( word )
	local inv, i;

	inv := [];
	for i in Reversed( [1..Length(word)] ) do
		if IsInt( word[i] ) then
			Add( inv, -word[i] );
		else
			Add( inv, word[i] );
		fi;
	od;

	return LeftCanonicalFormWordOfAutomorphismOfF2( inv );
end;

WordOfAutomorphismInnerAutomorphismOfF2 := function( inn )
	local conj, word, i;

	if IsAutomorphismOfF2( inn ) then
		conj := ConjugacyElementInnerAutomorphismOfF2( inn );
	elif IsGroupHomomorphism( inn ) then
		conj := ConjugatorOfConjugatorIsomorphism( inn );
	fi;

	conj := LetterRepAssocWord( conj );
	word := [];

	for i in [1..Length(conj)] do
		if conj[i] = 1 then
			word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( word, [ "d", 2, 3, 2, 2, 3, 2 ] ) );
		elif conj[i] = -1 then
			word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( word, [ "d", 3, 2, 1, 1, 2, 3 ] ) );
		elif conj[i] = 2 then
			word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( word, [ "d", 1, 2, 1, 3, 2, 3 ] ) );
		elif conj[i] = -2 then
			word := LeftCanonicalFormWordOfAutomorphismOfF2( Concatenation( word, [ "d", 2, 1, 3, 2, 1, 1 ] ) );
		fi;
	od;

	return word;

end;	

InstallMethod( AutomorphismOfF2ByLCF,
	"For a left canonical form",
	[ IsFreeGroup, IsList ],
	function( F, lcf )
		local gF, gens, invs, fun, i, v, w;

		gens := GeneratorsOfGroupOfAutomorphismsOfF2( F );
		invs := InverseOfGeneratorsOfGroupOfAutomorphismsOfF2( F );
		gF   := GeneratorsOfGroup( F );
		fun  := GroupHomomorphismByImagesNC( F, F, gF, gF );
		for i in [1..Length(lcf)] do
			if lcf[i] = 1 then
				fun := fun*gens[2];
			elif lcf[i] = 2 then
				fun := fun*gens[3];
			elif lcf[i] = 3 then
				fun := fun*gens[4];
			elif lcf[i] = -1 then
				fun := fun*invs[1];
			elif lcf[i] = -2 then
				fun := fun*invs[2];
			elif lcf[i] = -3 then
				fun := fun*invs[3];
			elif lcf[i] = "s" then
				fun := fun*gens[1];
			elif lcf[i] = "d" then
				fun := fun*gens[5];
			else
				Error( "Word is not a word of automorphisms." );
			fi;
		od;
		fun := EndomorphismOfF2( fun );

		return AutomorphismOfF2( fun );
	end
);

CentralizerSpecialAutomorphismOfF2 := function( a )
	local b, cent, i;

	if not IsSpecialAutomorphismOfF2( a ) then
		Error( "a must be a special automorphism." );
	fi;

	if IsIdentityAutomorphismOfF2( a ) then
		cent := GeneratorsOfGroupOfAutomorphismsOfF2( a!.source ){[2,3,4]};
		cent := List( cent, EndomorphismOfF2 );
		return List( cent, AutomorphismOfF2 );
	fi;
	
	b := LeftCanonicalFormOfAutomorphismOfF2( a );
	b := WordOfSpecialAutomorphismOfF2ToBraidWord( b );

	AutF2WriteJSON( b );
	AutF2CallCpp( "cent" );
	cent := AutF2ReadJSON( );

	for i in [1..Length(cent)] do
		cent[i] := BraidWordToWordOfSpecialAutomorphismOfF2( cent[i] );
		cent[i] := AutomorphismOfF2ByLCF( a!.source, cent[i] );
	od; 

	return cent;
end;


RandomAutomorphismOfF2 := function( F, length )
	local gens, aut, i;

	gens := ["s","d",-3,-2,-1,1,2,3];
	aut  := [];

	for i in [1..length] do
		Add( aut, RandomList( gens ) );
	od;

	aut := LeftCanonicalFormWordOfAutomorphismOfF2( aut );
	
	while Length(aut) < length do
		Add( aut, RandomList( gens ) );
		aut := LeftCanonicalFormWordOfAutomorphismOfF2( aut );
	od;

	if Length( aut ) > length then
		aut := aut{ [1..length] };
	fi;
		
	return AutomorphismOfF2ByLCF( F, aut );
end;