import sys, os
sys.path.insert(0, '/home/agent/stage3/src/repo')
os.chdir(sys.argv[1])
from db.vdjbase_maint import create_single_database
class Job:
    def update_state(self, meta=None, state=None):
        print('status: %s' % (meta or {}).get('value'))
success, result = create_single_database(Job(), 'Human', sys.argv[2], os.getcwd() + '/', True)
print('success:', success)
for r in result:
    print(r)
