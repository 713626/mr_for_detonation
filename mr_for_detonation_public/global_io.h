#ifndef GLOBAL_IO_H
#define GLOBAL_IO_H
//#include <cstdio>
//#include <iostream>
//#include <iomanip>
//#include <cstdlib>
//#include <fstream>
//#include <string.h>
#include "glbcls.h"


 void sp_General_setup_output(Initialization &This_Ini); void Error_dt(void);
 void Error_dt_toolarge(void);
 void Error_LU(bool diffusive);
 void Error_FLUXM(void);

#endif // GLOBAL_IO_H
