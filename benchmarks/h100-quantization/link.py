from pathlib import Path
import os,sys,shlex,subprocess
b=Path(os.environ['base'])
local=Path.cwd()
args=shlex.split((b/'CMakeFiles/blamm.dir/link.txt').read_text())
args=[a for a in args if '--dependency-file' not in a]
args[args.index('blamm')]=str(local/sys.argv[1])
for arg in sys.argv[2:]:
    name,obj=arg.split('=')
    if name=='+': args.insert(1,str(local/obj))
    else: args[args.index('CMakeFiles/blamm.dir/src/'+name+'.o')]=str(local/obj)
subprocess.run(args,cwd=b,check=True)
