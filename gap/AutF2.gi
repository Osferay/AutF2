#
# AutF2: Computations for the automorphisms group of F2
#
# Implementations
#
InstallMethod(AutomorphismOfF2Family,
    "for a family",
    [ IsFamily ],
    function( Fam )
        local F;

        F:= NewFamily( "AutomorphismOfF2Family", IsAutomorphismOfF2 );

        if HasCharacteristic( Fam ) then
            SetCharacteristic( F, Characteristic( Fam ) );
        fi;

        return F;
    end 
);

InstallMethod( AutomorphismOfF2,
	"for an endomorphism of F2",
	[ IsEndomorphismOfF2 ],
	function( endo )
		local aut, imgs;

		if IsSurjectiveEndomorphismOfF2( endo ) then
			imgs := GeneratorsOfGroup( endo!.freeGroup );
			imgs := List( imgs, x -> ImageElm( endo!.map, x ) );

        	aut := rec( source := endo!.freeGroup, map := endo!.map, imgs := imgs );

        	aut := Objectify( NewType( AutomorphismOfF2Family( FamilyObj( aut ) ), IsAutomorphismOfF2 and RepAutomorphismOfF2 ),
            	           aut ) ;
        	return( aut );
		else
			return false;
		fi;
	end
);

InstallOtherMethod( AutomorphismOfF2, 
    "for a free group and the images of an automorphism", 
    [ IsFreeGroup, IsList ], 
    function( F, imgs )
		local aut;

		aut := EndomorphismOfF2( F, imgs );
        return AutomorphismOfF2( aut );
    end 
);

InstallMethod( ImageOfBasisByAutomorphismOfF2, "for an automorphism of F2", [ IsAutomorphismOfF2 ],
	function( aut )
		return aut!.imgs;
end );

InstallMethod( PrintObj, "for an automorphism of F2", [ IsAutomorphismOfF2 ],
    function( aut )
		Print( "Automorphism of F2 with image ", ImageOfBasisByAutomorphismOfF2( aut ) );
    end 
);

InstallMethod( IsIdentityAutomorphismOfF2, 
	"for an automorphism of F2",
	[ IsAutomorphismOfF2 ],
	function( aut )
		local map, F;

		map := aut!.map;
		F   := aut!.source;
		return ( GeneratorsOfGroup(F) = ImageOfBasisByAutomorphismOfF2( aut ) );

end);

InstallMethod( MatrixRepresentationOfAutomorphismOfF2,
	"for an automorphism of F2",
	[ IsAutomorphismOfF2 ],
	function( aut )
		local imgs, x1, x2, y1, y2;

		imgs := ImageOfBasisByAutomorphismOfF2( aut );
		imgs := List( imgs, LetterRepAssocWord );
		
		x1   := Sum( Filtered( imgs[1], x -> AbsInt(x) = 1 ) );
		y1   := Sum( Filtered( imgs[1], x -> AbsInt(x) = 2 ) )/2;
		x2   := Sum( Filtered( imgs[2], x -> AbsInt(x) = 1 ) );
		y2   := Sum( Filtered( imgs[2], x -> AbsInt(x) = 2 ) )/2;

		return [[x1,y1],[x2,y2]];
end );

InstallMethod( IsSpecialAutomorphismOfF2,
	"for an automorphism of F2",
	[ IsAutomorphismOfF2 ],
	function( aut )
		local M;
		M := MatrixRepresentationOfAutomorphismOfF2(aut);
		return DeterminantIntMat(M) = 1;

end );

InstallOtherMethod( \*,
	"for automorphisms of F2",
	[ IsAutomorphismOfF2, IsAutomorphismOfF2 ],
	function( aut1, aut2 )
		local map;

		if aut1!.source <> aut2!.source then
			Error( "The free groups of the automorphisms are different." );
		fi;

		map := aut1!.map*aut2!.map;
		map := EndomorphismOfF2( map );
		SetIsSurjectiveEndomorphismOfF2( map, true );

		return AutomorphismOfF2( map );	
end);

InstallOtherMethod( Inverse,
	"for automorphisms of F2",
	[ IsAutomorphismOfF2 ],
	function( aut )
		local 	map;

		map := Inverse(aut!.map);
		map := EndomorphismOfF2( map );
		SetIsSurjectiveEndomorphismOfF2( map, true );
		
		return AutomorphismOfF2( map );
end );

InstallOtherMethod( \^,
	"for automorphisms of F2",
	[ IsAutomorphismOfF2, IsInt ],
	function( aut, e)
		local i, pow, mul;
		
		if e = 0 then
			return AutomorphismOfF2( EndomorphismOfF2( IdentityMapping( aut!.source ) ) );
		fi;
		
		if e < 0 then
			pow := Inverse( aut );
			mul := Inverse( aut );
		else
			pow := aut;
			mul := aut;
		fi;

		for i in [2.. AbsInt(e)] do
			pow := pow * mul;
		od;
		return pow;
end);

InstallOtherMethod( \^,
	"for two automorphisms of F2",
	[ IsAutomorphismOfF2, IsAutomorphismOfF2 ],
	function( a, b )
		return b^-1*a*b;
end);

InstallOtherMethod( Comm,
	"for two automorphisms of F2",
	[ IsAutomorphismOfF2, IsAutomorphismOfF2 ],
	function( a, b )
		local new;

		if a!.freeGroup <> b!.freeGroup then
			Error( "The free groups of the automorphisms are different." );
		fi;

		return a^-1*a^b;
end);

InstallOtherMethod( Order,
	"for automorphisms of F2",
	[ IsAutomorphismOfF2 ],
	function( aut )
		local i, o;
		
		o := [1,2,3,4];
		for i in o do
			if IsIdentityAutomorphismOfF2(aut^i) then
				return i;
			fi;
		od;
		return infinity;
end);

InstallMethod( ImageByAutomorphismOfF2,
	"for an automorphism of F2 and an element of F2",
	[ IsAutomorphismOfF2, IsAssocWordWithInverse ],
	function( aut, w )
	local	map;
	
	if not w in aut!.source then
		Error( "The given word has to be in the same free group as the automorphism." );
	fi;

	map := aut!.map;

	return ImageElm( map, w );
end);

InstallMethod( IsInnerAutomorphismOfF2,
	"for automorphisms of F2",
	[ IsAutomorphismOfF2 ],
	function(aut)
		local	F, gens, imgs, c1, c2;

		F    := aut!.source;
		gens := GeneratorsOfGroup( aut!.source );
		imgs := ImageOfBasisByAutomorphismOfF2( aut );
		c1   := RepresentativeAction( F, gens[1], imgs[1] );
		c2   := RepresentativeAction( F, gens[2], imgs[2] );
		
		if not IsBool( c1 ) and not IsBool( c2 ) then
				if IsSuffix( c1, c2 ) then
					SetConjugacyElementInnerAutomorphismOfF2( aut, c1 );
					return true;
				elif IsSuffix( c2, c1 ) then
					SetConjugacyElementInnerAutomorphismOfF2( aut, c2 );
					return true;
				else
					return false;
				fi;
		fi;			

		return false;
	
end );

InstallMethod( ConjugacyElementInnerAutomorphismOfF2,
	"for a conjugacy automorphism in F2",
	[ IsAutomorphismOfF2 ],
	function( aut )
		if HasConjugacyElementInnerAutomorphismOfF2(aut) then
			return ConjugacyElementInnerAutomorphismOfF2( aut );
		elif IsInnerAutomorphismOfF2( aut ) then
			return ConjugacyElementInnerAutomorphismOfF2( aut );
		else
			return fail;
		fi;
end );

InstallMethod( InnerAutomorphismOfF2,
	"for a conjugating element in F2",
	[ IsFreeGroup, IsAssocWordWithInverse ],
	function( F, w )
		local gens, imgs, aut, map;

		if Rank(F) <> 2 then
			Error( "This function is only for the free group of rank 2.");
		elif not w in F then
			Error( "The word has to be in the given free group." );
		fi;

		map  := ConjugatorAutomorphism( w );
		aut  := EndomorphismOfF2( map );
		SetIsSurjectiveEndomorphismOfF2( aut, true );

		SetIsInnerAutomorphismOfF2( aut, true );
		SetConjugacyElementInnerAutomorphismOfF2( aut, w );

		return aut;
end);

InstallOtherMethod( \=,
	"for two automorphisms of F2",
	[ IsAutomorphismOfF2, IsAutomorphismOfF2 ],
	function( a, b )

	return ImageOfBasisByAutomorphismOfF2( a ) = ImageOfBasisByAutomorphismOfF2( b );
end );