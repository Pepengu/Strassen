with (import <nixpkgs> {});
let
    tex = (
        pkgs.texlive.combine {
            inherit (pkgs.texlive)
            scheme-full
            pdftex 
            listings 
            latexmk;
        }
    );
in
    mkShell {
        buildInputs = [
            tex
            nodePackages.npm
            tree-sitter-grammars.tree-sitter-latex
            vimPlugins.nvim-treesitter-parsers.latex
        ];
    }
