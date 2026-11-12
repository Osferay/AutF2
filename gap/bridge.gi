LoadPackage( "json" );

# The file through which GAP and braidgap exchange data. It lives in a
# temporary directory of this GAP process: sessions running at the same time
# must not share it, and the package directory need not be writable.
AUTF2_EXCHANGE_FILE := fail;

AutF2ExchangeFile := function( )
    if AUTF2_EXCHANGE_FILE = fail then
        AUTF2_EXCHANGE_FILE := Filename( DirectoryTemporary(), "todo.json" );
    fi;

    return AUTF2_EXCHANGE_FILE;
end;

AutF2CallCpp := function( func )
    local filename, cpp;

    filename := DirectoriesPackageLibrary( "autf2", "src" );
    cpp := Filename( filename[1], "braidgap" );
    filename := AutF2ExchangeFile();
    filename := Concatenation( cpp, " \"", filename, "\"", " \"", func, "\"" );       
    Exec( filename );

end;

AutF2WriteJSON := function( value )
    local filename, stream;

    filename := AutF2ExchangeFile();

    stream   := OutputTextFile( filename, false );
    GapToJsonStream( stream, value );
    CloseStream( stream );

    return true;
end;

AutF2ReadJSON := function( )
    local filename, stream, value;

    filename := AutF2ExchangeFile();

    stream   := InputTextFile( filename );
    value    := JsonStreamToGap( stream );
    CloseStream( stream );

    return value;
end;