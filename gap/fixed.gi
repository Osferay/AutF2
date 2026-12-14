FixedSubgroupSpecialAutomorphismOfF2 := function( aut )
    local cent, gens, word, fix, i, j, t;

    if not IsSpecialAutomorphismOfF2( aut ) then
        Error( "input has to be a special automorphism." );
    fi;

    cent := CentralizerSpecialAutomorphismOfF2( aut );
    gens := List( cent, MatrixRepresentationOfAutomorphismOfF2 );
    word := TrivialWordsSL2Z( gens );
    fix  := [];

    if word = [] then
        return fix;
    fi;
    
    for i in [1..Length(word)] do
        t := ProductAutomorphismsOfF2ByWord( cent, word[i] );
        Add( fix, t );
	od;
    
    fix := List( fix, ConjugacyElementInnerAutomorphismOfF2 );
    fix := NielsenReducedSet( fix );

    return fix;
end;

InstallGlobalFunction( FixedSubgroupAutomorphismOfF2, function( aut )
    local fix2, s2, s4, s4y, c;

    if IsSpecialAutomorphismOfF2( aut ) then
        return FixedSubgroupSpecialAutomorphismOfF2( aut );
    fi;

    if Order( aut ) = infinity then
        fix2 := FixedSubgroupSpecialAutomorphismOfF2( aut^2 );

        if Length( fix2 ) = 2 then
            if ImageByAutomorphismOfF2( aut, fix2[1] ) = fix2[1] then
                return [ fix2[1] ];
            elif ImageByAutomorphismOfF2( aut, fix2[2] ) = fix2[2] then
                return [ fix2[2] ];
            else
                return [];
            fi;

        elif Length( fix2 ) = 1 then
            if ImageByAutomorphismOfF2( aut, fix2[1] ) = fix2[1] then
                return [ fix2[1] ];
            else
                return [];
            fi;

        else
            return [];
        fi;
    else
        c := ConjugacyClassFiniteAutomorphismOfF2( aut );

        if c.id = 1 or c.id = 4 then
            return [];
        else
            return [ ImageByAutomorphismOfF2( c.conj^-1, aut!.freeGroup.1 ) ];
        fi;
    fi;
end );       