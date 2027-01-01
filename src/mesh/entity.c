#include <assert.h>
#include <string.h>

#include "mesh.h"
#include "teal.h"

int mesh_entity_index(const Mesh *mesh, const char *entity)
{
    assert(mesh && entity);
    for (int i = 0; i < mesh->entities.off_boundary; i++) {
        if (!strcmp(mesh->entities.name[i], entity)) {
            return i;
        }
    }
    teal_error("invalid entity (%s)", entity);
}
