import os
import sys

sys.path.insert(0, '/home/agent/stage3/src/repo')
os.chdir(sys.argv[1])

# The builder lives in the evidence-build repo clone, so this import must follow
# the sys.path manipulation above (intentional ordering, hence the noqa).
from db.vdjbase_maint import create_single_database  # noqa: E402


class Job:
    def update_state(self, meta=None, state=None):
        print('status: %s' % (meta or {}).get('value'))


success, result = create_single_database(Job(), 'Human', sys.argv[2], os.getcwd() + '/', True)

print('success:', success)
for r in result:
    print(r)
