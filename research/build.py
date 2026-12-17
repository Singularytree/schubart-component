import flint,subprocess,pathlib
L=next((pathlib.Path(flint.__file__).resolve().parents[1]/'python_flint.libs').glob('libflint-*.so*'))
subprocess.run(['g++','-std=c++17','-O3','-fPIC','-shared','transport.cpp',str(L),'-o','kernel.so'],check=True)
