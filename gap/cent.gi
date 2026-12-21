## Solves if a and a^b are conjugate by an inner automorphism ##
SolveInnerConjugacyAutF2 := function( a, b )
    local Id, v, a1, f, z0, h0;
    
    Id := AutomorphismOfF2( a!.freeGroup, [ ] );

    v  := a^-1*(a^b);
    a1 := AutF2_ReduceToQuestion2( a, v, Id );

    if not IsBool( a1 ) then
		f  := a1[3];
		z0 := a1[2];
						
		h0 := AutF2_SolveQuestion2( a, z0 );

		if not IsBool(h0) then
			h0 := InnerAutomorphismOfF2( a!.freeGroup, h0 );
			return b*(h0*f)^-1;
		fi;
	fi;

    return false;
end;


InstallGlobalFunction( "CentralizerAutomorphismOfF2", function( aut )
    local C, sigma, c, s2, px, py, A, CA, b, D, e, Fix, tmp;

    if IsSpecialAutomorphismOfF2( aut ) then
        C     := CentralizerSpecialAutomorphismOfF2( aut );
        sigma := AutomorphismOfF2( aut!.freeGroup, ["s"] );
        c     := ConjugacySpecialAutomorphismOfF2( aut, aut^sigma);
        if not IsBool(c) then
            Add( C, sigma*c^-1 );
        fi;
    
    elif Order( aut ) = infinity then
        s2 := AutomorphismOfF2( aut!.freeGroup, [ 1, 2, 3, 1, 2, 3 ] );

        A  := MatrixRepresentationOfAutomorphismOfF2( aut );
        CA := CentralizerGL2Z( A );
        b  := AutomorphismOfF2ByMatrix( aut!.freeGroup, CA.gen );
        D  := DivisorsInt( CA.exponent );
        
        C  := [];
        tmp:= [];
        c := SolveInnerConjugacyAutF2( aut, s2 );

        if not IsBool(c) then
            Add( C, c );
        fi;
        
        for e in D do
            if IsEvenInt( e ) and IsEmpty(C) then
                c := SolveInnerConjugacyAutF2( aut, s2*b^e );
                
                if not IsBool(c) then
                    Add( C, c );
                fi;
            fi;


            if IsEmpty( tmp ) then
                c := SolveInnerConjugacyAutF2( aut, b^e );
                
                if not IsBool(c) then
                    Add( tmp, c );
                    Add( C, c );
                fi;
            fi; 
        od;

        Fix := FixedSubgroupAutomorphismOfF2( aut );
        if not IsEmpty( Fix ) then
            Add( C, InnerAutomorphismOfF2( aut!.freeGroup, Fix[1] ) );
        fi;

        return C;
    else
        s2    := AutomorphismOfF2( aut!.freeGroup, [ 1, 2, 3, 1, 2, 3 ] );
        c     := ConjugacyClassFiniteAutomorphismOfF2( aut );

        if c.id = 1 then
            C := [ aut, s2^(c.conj^-1) ];
        elif c.id = 3 then
            px := AutomorphismOfF2( aut!.freeGroup, [ "d", 2, 3, 2, 2, 3, 2 ] );
            C := [ aut, s2^(c.conj^-1), px^(c.conj^-1) ];
        else
            py := AutomorphismOfF2( aut!.freeGroup, [ "d", 1, 3, 1, 1, 3, 1 ] );
            C := [ aut, s2^(c.conj^-1), py^(c.conj^-1) ];
        fi;
    fi;

    return C;
end );