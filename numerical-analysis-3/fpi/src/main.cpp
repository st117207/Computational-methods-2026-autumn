#include <iostream>

#include "fpi.h"

int main(int argc, char* argv[])
{
    std::cout<<"Basic demo\n";
    for(int i = 0; i < argc; ++i)
    {
        std::cout<<argv[i];
        if(i==argc-1)
        {
            std::cout << std::endl;
        }
        else
        {
            std::cout << " ";
        }
    }
}
