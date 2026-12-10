(* PARSE CHECK -- run this instead of a 13-minute integration.
   ToExpression on the whole file with Hold catches every syntax error,
   including unbalanced brackets, stray `)`, and `Module[{..};`.

   Files are located relative to this script, so it works from a fresh
   checkout as well as from the working tree.  Run:
       wolframscript -file parsechk.wls                                          *)

here = If[StringLength[$InputFileName] > 0,
   DirectoryName[$InputFileName], Directory[]];

(* the scripts sit beside this file in code/, and in laser/ in the working
   tree; try this directory first, then its parent, then parent/laser *)
dirs = {here, DirectoryName[here],
   FileNameJoin[{DirectoryName[here], "laser"}],
   FileNameJoin[{here, "laser"}]};

locate[name_] := SelectFirst[FileNameJoin[{#, name}] & /@ dirs,
   FileExistsQ, $Failed];

names = {"stage1.wls", "stage2.wls", "stage3.wls", "regen.wls"};

Do[
  path = locate[nm];
  If[path === $Failed,
   Print[nm, " -> NOT FOUND"],
   sr = Import[path, "Text"];
   r = Quiet@Check[ToExpression[sr, InputForm, Hold], $Failed];
   Print[nm, " -> ", If[r === $Failed, "PARSE FAIL",
     "PARSE OK   expressions: " <> ToString[Length[r]]]]],
  {nm, names}];
