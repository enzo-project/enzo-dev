#ifdef USE_UUID
#include "uuid/uuid.h"
#endif

void get_uuid(char *buffer){
#ifdef USE_UUID
  uuid_t uuid_buf;
  uuid_generate(uuid_buf);
  uuid_unparse(uuid_buf, buffer);
#endif
}
