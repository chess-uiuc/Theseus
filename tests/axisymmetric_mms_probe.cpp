#include "verification/mms/AxisymmetricCNSMMS.hpp"
#include <iostream>
#include <iomanip>
int main()
{
  double z,r,mu,Pr;
  std::cout << std::setprecision(17);
  while (std::cin >> z >> r >> mu >> Pr)
    {
      double state[4],forcing[4];
      Theseus::Sources::AxisymmetricCNSMMS(z,r,mu,mu*3.5/Pr,state,forcing);
      for (double value:state) { std::cout << value << ' '; }
      for (double value:forcing) { std::cout << value << ' '; }
      std::cout << '\n';
    }
}
