#include "mesh.h"
#include "teal.h"

int main(int argc, char **argv)
{
    teal_init(&argc, &argv);

    Mesh *mesh = mesh_read("test/1_mesh/periodic.msh");
    mesh_generate(mesh);
    mesh_validate(mesh);

    mesh_destroy(mesh);

    teal_deinit();
}
