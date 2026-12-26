"""Instrument the reviewed source without modifying its directory."""
from hashlib import sha256
from pathlib import Path
import subprocess
import tempfile

folder = Path(__file__).resolve().parent
source = (folder / 'waterbag.cpp').read_text()
digest = sha256(source.encode()).hexdigest()
print('Input SHA256', digest, flush=True)
if digest != 'e16823ee8924156c363593636eede29f42bfaf567421c857b7ca3c6b6788b234':
    raise ValueError('Review the new input before instrumenting it')

a = source.index('double up(')
b = source.index('struct I {', a)
bit_rounding = source[a:b].replace('up(', 'up_bits(').replace('down(', 'down_bits(')
source = source[:a] + bit_rounding + r'''
#include <cassert>
#include <map>
#include <string>
std::map<std::string,int> reason;
constexpr double inf=numeric_limits<double>::infinity();
double up(double x) {
    assert(isfinite(x));
    double one=std::nextafter(x, inf);
    assert(up_bits(x)==one);
    return std::nextafter(one, inf);
}
double down(double x) {
    assert(isfinite(x));
    double one=std::nextafter(x, -inf);
    assert(down_bits(x)==one);
    return std::nextafter(one, -inf);
}
int passed=0, rejected=0, nstars=0;
double minBaseD=1;
''' + source[b:]

for before, after in [
    ('bool success=false;', '''bool success=false;
        bool accepted=false;
        const I before=result.energy;
        const double start_z=z, start_D=result.minD;
    '''),
    ('if(energy) result.energy=result.energy+', '''
                assert(dt.l>0 && dt.l<=d && d<=dt.h);
                assert(endpoint-z==d && endpoint-d==z);
                assert(trange.l<=1-endpoint && 1-z<=trange.h);
                assert(full_range.x.a.l>0 && full_range.v.a.l>0);
                assert((1-2*H.a*full_range.x.a*full_range.v.a).l>.5);
                accepted=true; passed++;
                if(energy) result.energy=result.energy+'''),
    ('catch(const runtime_error &) {', '''catch(const runtime_error &error) {
                assert(!accepted && start_z==z && start_D==result.minD);
                assert(before.l==result.energy.l && before.h==result.energy.h);
                reason[error.what()]++;
                rejected++;
    '''),
    ('State y=central_state(H),point=central_state(center);', '''
    State y=central_state(H),point=central_state(center);
    auto baseD=1-2*H.a*I(0,15*start)*I(.2,.8);
    assert(baseD.l>.5);
    minBaseD=min(minBaseD,baseD.l);
    nstars++;'''),
    ('result.slope=2*', 'assert((1-2*C.a).l>.5); result.slope=2*'),
    ('puts("All waterbag inequalities certified.");', r'''
    printf("Slabs plus endpoints %d. Accepted steps %d. Rejected steps %d. Center D >= %.9g (approx.)\n", nstars,passed,rejected,minBaseD);
    for(auto &[description,count] : reason)
        printf("Rejected %d for %s before changing the state.\n",count,description.c_str());
    assert(nstars==394);
    assert(!(fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW)));
    puts("All widened checks passed.");'''),
]:
    if source.count(before) != 1:
        raise ValueError('Unrecognized insertion point')
    source = source.replace(before, after)

with tempfile.TemporaryDirectory(dir=folder) as tmp:
    exe = Path(tmp) / 'verify'
    flags = ['-std=c++20','-O3','-fno-fast-math','-ffp-model=strict','-ffp-contract=off']
    subprocess.run(['clang++','-x','c++', *flags, '-o', exe, '-'], input=source, text=True, check=True)
    subprocess.run([exe],check=True)
